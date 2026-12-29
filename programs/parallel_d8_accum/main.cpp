//This algorithm is discussed in the manuscript:
//    Barnes, R., 2017. Parallel non-divergent flow accumulation for trillion
//    cell digital elevation models on desktops or clusters. Environmental
//    Modelling & Software 92, 202–212. doi:10.1016/j.envsoft.2017.02.022

#include <richdem/common/Array2D.hpp>
#include <richdem/tiled/flow_accumulation.hpp>
#include <richdem/tiled/TileRaster.hpp>
#include <richdem/common/communication.hpp>
#include <richdem/common/grid_cell.hpp>
#include <richdem/common/Layoutfile.hpp>
#include <richdem/common/memory.hpp>
#include <richdem/common/timer.hpp>
#include <richdem/common/version.hpp>

#include <gdal_priv.h>

#include <cstdint>
#include <fstream> //For reading layout files
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream> //Used for parsing the <layout_file>
#include <string>
#include <vector>

using namespace richdem;

const std::string algname  = "Barnes (2017) Parallel Non-divergent Flow Accumulation";
const std::string citation = "Barnes, R., 2017. Parallel non-divergent flow accumulation for trillion cell digital elevation models on desktops or clusters. Environmental Modelling & Software 92, 202-212. doi:10.1016/j.envsoft.2017.02.022";

//We use the cstdint library here to ensure that the program behaves as expected
//across platforms, especially with respect to the expected limits of operation
//for data set sizes and labels. For instance, in C++, a signed integer must be
//at least 16 bits, but not necessarily more. We force a minimum of 32 bits as
//this is, after all, for use with large datasets.
#include <cstdint>

//Define operating system appropriate directory separators
#if defined(__unix__) || defined(__linux__) || defined(__APPLE__)
  #define SLASH_CHAR "/"
#elif defined(__WIN32__)
  #define SLASH_CHAR "\\"
#endif

//TODO: Is it possible to run this without mpirun if we specify a single node
//job?

//TODO: What are these for?
const int TAG_WHICH_JOB   = 0;
const int TAG_TILE_DATA   = 1;
const int TAG_DONE_FIRST  = 2;
const int TAG_SECOND_DATA = 3;
const int TAG_DONE_SECOND = 4;

const int SYNC_MSG_KILL = 0;
const int JOB_FIRST     = 2;
const int JOB_SECOND    = 3;

const uint8_t FLIP_VERT   = 1;
const uint8_t FLIP_HORZ   = 2;

//Using int32_t here would allow a single cell to represent flow accumulations
//stemming from a ~46,340^2 cell area. Using uint32_t bumps that to ~65,535^2
//cells. This is easily exceeded in a rather large DEM. Therefore, we would like
//to use int64_t, which allows 3,037,000,499^2 cells. However, GDAL is silly and
//does not allow for 64-bit integers. Therefore, we use double. The IEEE754
//double-precision floating-point type has a 53-bit significand. This is
//sufficient to capture a 94,906,265^2 area.
typedef double accum_t;

//Valid flowdirs are in the range 0-8, inclusive. 0 is the center and 1-8,
//inclusive, are the 8 cells around the central cell. An extra value is needed
//to indicate NoData. Therefore, uint8_t is appropriate.
typedef uint8_t pd8_flowdir_t;

class TileInfo{
 private:
  friend class cereal::access;
  template<class Archive>
  void serialize(Archive & ar){
    ar(flip,
       x,
       y,
       width,
       height,
       gridx,
       gridy,
       nullTile,
       filename,
       outputname,
       retention,
       many,
       analysis);
  }
 public:
  uint8_t     flip;
  int32_t     x,y,gridx,gridy,width,height;
  bool        nullTile;
  bool        many;
  std::string filename;
  std::string outputname;
  std::string retention;
  std::string analysis;   //Command line command used to invoke everything
  TileInfo(){
    nullTile = true;
  }
  TileInfo(std::string filename, std::string outputname, std::string retention, int32_t gridx, int32_t gridy, int32_t x, int32_t y, int32_t width, int32_t height, bool many, std::string analysis){
    this->nullTile   = false;
    this->x          = x;
    this->y          = y;
    this->width      = width;
    this->height     = height;
    this->gridx      = gridx;
    this->gridy      = gridy;
    this->filename   = filename;
    this->outputname = outputname;
    this->retention  = retention;
    this->flip       = 0;
    this->many       = many;
    this->analysis   = analysis;
  }
};

typedef std::vector< std::vector< TileInfo > > TileGrid;


class TimeInfo {
 private:
  friend class cereal::access;
  template<class Archive>
  void serialize(Archive & ar){
    ar(calc,overall,io,vmpeak,vmhwm);
  }
 public:
  double calc, overall, io;
  long vmpeak, vmhwm;
  TimeInfo() {
    calc=overall=io=0;
    vmpeak=vmhwm=0;
  }
  TimeInfo(double calc, double overall, double io, long vmpeak, long vmhwm) :
      calc(calc), overall(overall), io(io), vmpeak(vmpeak), vmhwm(vmhwm) {}
  TimeInfo& operator+=(const TimeInfo& o){
    calc    += o.calc;
    overall += o.overall;
    io      += o.io;
    vmpeak   = std::max(vmpeak,o.vmpeak);
    vmhwm    = std::max(vmhwm,o.vmhwm);
    return *this;
  }
};

template<class elev_t>
class Job1 {
 private:
  friend class cereal::access;
  template<class Archive>
  void serialize(Archive & ar){
    ar(summary,
       time_info,
       gridy,
       gridx);
  }
 public:
  tiled::AccumulationSummary summary;
  TimeInfo time_info;
  int gridy, gridx;
  Job1(){}
};



template<class T> using Job1Grid    = std::vector< std::vector< Job1<T> > >;
template<class T> using Job2        = std::vector<accum_t>;
template<class T> using StorageType = std::map<std::pair<int,int>, std::pair< TileRaster<pd8_flowdir_t>, TileRaster<accum_t> > >;



template<class T>
class ConsumerSpecifics {
 public:
  Timer timer_io;
  Timer timer_calc;

 private:
  TileRaster<pd8_flowdir_t> flowdirs;
  TileRaster<accum_t  >  accum;
  tiled::AccumulationSummary summary;

 public:
  void LoadFromEvict(const TileInfo &tile){
    #ifdef DEBUG
      std::cerr<<"d Grid tile: "<<tile.gridx<<","<<tile.gridy<<std::endl;
      std::cerr<<"d Opening "<<tile.filename<<" as flowdirs."<<std::endl;
    #endif

    timer_io.start();
    flowdirs = TileRaster<pd8_flowdir_t>(tile.filename, false, tile.x, tile.y, tile.width, tile.height);

    //TODO: Figure out a clever way to allow tiles of different widths/heights
    if(flowdirs.width()!=tile.width){
      std::cerr<<"E Tile '"<<tile.filename<<"' had unexpected width. Found "<<flowdirs.width()<<" expected "<<tile.width<<std::endl;
      throw std::runtime_error("Unexpected width.");
    }

    if(flowdirs.height()!=tile.height){
      std::cerr<<"E Tile '"<<tile.filename<<"' had unexpected height. Found "<<flowdirs.height()<<" expected "<<tile.height<<std::endl;
      throw std::runtime_error("Unexpected height.");
    }

    flowdirs.printStamp(5,"LoadFromEvict() before reorientation");

    if(tile.flip & FLIP_VERT)
      flowdirs.flipVert();
    if(tile.flip & FLIP_HORZ)
      flowdirs.flipHorz();
    timer_io.stop();

    flowdirs.printStamp(5,"LoadFromEvict() after reorientation");

    accum.templateCopy(flowdirs);
    timer_calc.start();
    summary = tiled::SummarizeAccumulation(flowdirs, accum);
    timer_calc.stop();
  }

  void FirstRound(Job1<T> &job1){
    job1.summary = std::move(summary);
  }

  void SecondRound(const TileInfo &tile, Job2<T> &job2){
    #ifdef DEBUG
      std::cerr<<"d SECOND ROUND"<<std::endl;
      std::cerr<<"d Grid tile: "<<tile.gridx<<","<<tile.gridy<<std::endl;
    #endif

    timer_calc.start();
    tiled::FinishAccumulation(flowdirs, accum, job2);
    accum.setNoData(ACCUM_NO_DATA);
    for(auto i=accum.i0();i<accum.size();i++)
      if(flowdirs.isNoData(i))
        accum(i) = ACCUM_NO_DATA;
    timer_calc.stop();

    //At this point we're done with the calculation! Boo-yeah!

    accum.printStamp(5,"Saving output before reorientation");

    timer_io.start();
    if(tile.flip & FLIP_HORZ)
      accum.flipHorz();
    if(tile.flip & FLIP_VERT)
      accum.flipVert();
    timer_io.stop();

    accum.printStamp(5,"Saving output after reorientation");

    timer_io.start();
    accum.saveGDAL(tile.outputname, tile.analysis, tile.x, tile.y);
    timer_io.stop();
  }

  void SaveToCache(const TileInfo &tile){
    timer_io.start();
    flowdirs.setCacheFilename(tile.retention+"-flowdirs.dat");
    accum.setCacheFilename(tile.retention+"-accum.dat");
    flowdirs.dumpData();
    accum.dumpData();
    timer_io.stop();
  }

  void LoadFromCache(const TileInfo &tile){
    timer_io.start();
    flowdirs = TileRaster<pd8_flowdir_t>(tile.retention+"-flowdirs.dat", true);
    accum    = TileRaster<accum_t  >(tile.retention+"-accum.dat",    true);
    timer_io.stop();
  }

  void SaveToRetain(TileInfo &tile, StorageType<T> &storage){
    timer_io.start();
    auto &temp  = storage[std::make_pair(tile.gridy,tile.gridx)];
    temp.first  = std::move(flowdirs);
    temp.second = std::move(accum);
    timer_io.stop();
  }

  void LoadFromRetain(TileInfo &tile, StorageType<T> &storage){
    timer_io.start();
    auto &temp = storage.at(std::make_pair(tile.gridy,tile.gridx));
    flowdirs   = std::move(temp.first);
    accum      = std::move(temp.second);
    timer_io.stop();
  }
};



template<class T>
class ProducerSpecifics {
 public:
  Timer timer_calc;
  Timer timer_io;

 private:
  std::vector<std::vector<accum_t>> entering; //For each tile, the flow which enters its perimeter

 public:
  void Calculations(TileGrid &tiles, Job1Grid<T> &jobs1){
    std::cerr<<"p Solving for the flow between all tiles..."<<std::endl;
    timer_calc.start();
    std::vector<tiled::AccumulationSummary> summaries;
    for(auto &row: jobs1)
    for(auto &job: row)
      summaries.push_back(std::move(job.summary));

    //Clear the jobs1 data from memory since we no longer need it
    jobs1.clear();
    jobs1.shrink_to_fit();

    entering = tiled::SolveAccumulation(summaries, tiles[0].size());
    timer_calc.stop();
  }

  Job2<T> DistributeJob2(const TileGrid &tiles, int tx, int ty){
    return std::move(entering.at(ty*tiles[0].size()+tx));
  }
};



template<class T>
void Consumer(){
  TileInfo      tile;
  StorageType<T> storage;

  //Have the consumer process messages as long as they are coming using a
  //blocking receive to wait.
  while(true){
    // When probe returns, the status object has the size and other attributes
    // of the incoming message. Get the message size. TODO
    int the_job = CommGetTag(0);

    //This message indicates that everything is done and the Consumer should shut
    //down.
    if(the_job==SYNC_MSG_KILL){
      return;

    //This message indicates that the consumer should prepare to perform the
    //first part of the distributed Priority-Flood algorithm on an incoming job
    } else if (the_job==JOB_FIRST){
      Timer timer_overall;
      timer_overall.start();

      CommRecv(&tile, nullptr, 0);

      ConsumerSpecifics<T> consumer;
      Job1<T>              job1;

      job1.gridy = tile.gridy;
      job1.gridx = tile.gridx;

      consumer.LoadFromEvict(tile);

      consumer.FirstRound(job1);

      if(tile.retention=="@evict"){
        //Nothing to do: it will all get overwritten
      } else if(tile.retention=="@retain"){
        consumer.SaveToRetain(tile,storage);
      } else {
        consumer.SaveToCache(tile);
      }

      timer_overall.stop();

      long vmpeak, vmhwm;
      ProcessMemUsage(vmpeak,vmhwm);

      job1.time_info = TimeInfo(consumer.timer_calc.accumulated(),timer_overall.accumulated(),consumer.timer_io.accumulated(),vmpeak,vmhwm);

      CommSend(&job1,nullptr,0,TAG_DONE_FIRST);
    } else if (the_job==JOB_SECOND){
      Timer timer_overall;
      timer_overall.start();

      ConsumerSpecifics<T> consumer;
      Job2<T>              job2;

      CommRecv(&tile, &job2, 0);

      //These use the same logic as the analogous lines above
      if(tile.retention=="@evict")
        consumer.LoadFromEvict(tile);
      else if(tile.retention=="@retain")
        consumer.LoadFromRetain(tile,storage);
      else
        consumer.LoadFromCache(tile);

      consumer.SecondRound(tile, job2);

      timer_overall.stop();

      long vmpeak, vmhwm;
      ProcessMemUsage(vmpeak,vmhwm);

      TimeInfo temp(consumer.timer_calc.accumulated(), timer_overall.accumulated(), consumer.timer_io.accumulated(),vmpeak,vmhwm);
      CommSend(&temp, nullptr, 0, TAG_DONE_SECOND);
    }
  }
}







//Producer takes a collection of Jobs and delegates them to Consumers. Once all
//of the jobs have received their initial processing, it uses that information
//to compute the global properties necessary to the solution. Each Job, suitably
//modified, is then redelegated to a Consumer which ultimately finishes the
//processing.
template<class T>
void Producer(TileGrid &tiles){
  Timer timer_overall;
  timer_overall.start();

  ProducerSpecifics<T> producer;

  const int gridheight = tiles.size();
  const int gridwidth  = tiles.front().size();

  //How many processes to send to
  const int active_consumer_limit = CommSize()-1;
  //Used to hold message buffers while non-blocking sends are used
  std::vector<msg_type> msgs;
  //Number of jobs for which we are waiting for a return
  int jobs_out=0;

  ////////////////////////////////////////////////////////////
  //SEND JOBS

  //Distribute jobs to the consumers. Since this is non-blocking, all of the
  //jobs will be sent and then we will wait to hear back below.
  for(int y=0;y<gridheight;y++)
  for(int x=0;x<gridwidth;x++){
    if(tiles[y][x].nullTile)
      continue;

    msgs.push_back(CommPrepare(&tiles.at(y).at(x),nullptr));
    CommISend(msgs.back(), (jobs_out%active_consumer_limit)+1, JOB_FIRST);
    jobs_out++;
  }

  std::cerr<<"m Jobs created = "<<jobs_out<<std::endl;

  //Grid to hold returned jobs
  Job1Grid<T> jobs1(tiles.size(), std::vector< Job1<T> >(tiles[0].size()));
  while(jobs_out--){
    std::cerr<<"p Jobs remaining = "<<jobs_out<<std::endl;
    Job1<T> temp;
    CommRecv(&temp, nullptr, -1);
    jobs1.at(temp.gridy).at(temp.gridx) = temp;
  }

  std::cerr<<"n First stage Tx = "<<CommBytesSent()<<" B"<<std::endl;
  std::cerr<<"n First stage Rx = "<<CommBytesRecv()<<" B"<<std::endl;
  CommBytesReset();

  //Get timing info
  TimeInfo time_first_total;
  for(int y=0;y<gridheight;y++)
  for(int x=0;x<gridwidth;x++)
    time_first_total += jobs1[y][x].time_info;


  ////////////////////////////////////////////////////////////
  //PRODUCER NODE PERFORMS PROCESSING ON ALL THE RETURNED DATA

  producer.Calculations(tiles,jobs1);

  ////////////////////////////////////////////////////////////
  //SEND OUT JOBS TO FINALIZE GLOBAL SOLUTION

  //Reset these two variables
  jobs_out = 0;
  msgs     = std::vector<msg_type>();

  for(int y=0;y<gridheight;y++)
  for(int x=0;x<gridwidth;x++){
    if(tiles[y][x].nullTile)
      continue;

    auto job2 = producer.DistributeJob2(tiles, x, y);

    msgs.push_back(CommPrepare(&tiles.at(y).at(x),&job2));
    CommISend(msgs.back(), (jobs_out%active_consumer_limit)+1, JOB_SECOND);
    jobs_out++;
  }

  //There's no further processing to be done at this point, but we'll gather
  //timing and memory statistics from the consumers.
  TimeInfo time_second_total;

  while(jobs_out--){
    std::cerr<<"p Jobs left to receive = "<<jobs_out<<std::endl;
    TimeInfo temp;
    CommRecv(&temp, nullptr, -1);
    time_second_total += temp;
  }

  //Send out a message to tell the consumers to politely quit. Their job is
  //done.
  for(int i=1;i<CommSize();i++){
    int temp;
    CommSend(&temp,nullptr,i,SYNC_MSG_KILL);
  }

  timer_overall.stop();

  std::cerr<<"t First stage total overall time = "<<time_first_total.overall<<" s"<<std::endl;
  std::cerr<<"t First stage total IO time = "     <<time_first_total.io     <<" s"<<std::endl;
  std::cerr<<"t First stage total calc time = "   <<time_first_total.calc   <<" s"<<std::endl;
  std::cerr<<"r First stage peak child VmPeak = " <<time_first_total.vmpeak <<std::endl;
  std::cerr<<"r First stage peak child VmHWM = "  <<time_first_total.vmhwm  <<std::endl;

  std::cerr<<"n Second stage Tx = "<<CommBytesSent()<<" B"<<std::endl;
  std::cerr<<"n Second stage Rx = "<<CommBytesRecv()<<" B"<<std::endl;

  std::cerr<<"t Second stage total overall time = "<<time_second_total.overall<<" s"<<std::endl;
  std::cerr<<"t Second stage total IO time = "     <<time_second_total.io     <<" s"<<std::endl;
  std::cerr<<"t Second stage total calc time = "   <<time_second_total.calc   <<" s"<<std::endl;
  std::cerr<<"r Second stage peak child VmPeak = " <<time_second_total.vmpeak <<std::endl;
  std::cerr<<"r Second stage peak child VmHWM = "  <<time_second_total.vmhwm  <<std::endl;

  std::cerr<<"t Producer overall time = "<<timer_overall.accumulated()       <<" s"<<std::endl;
  std::cerr<<"t Producer calc time = "   <<producer.timer_calc.accumulated() <<" s"<<std::endl;

  long vmpeak, vmhwm;
  ProcessMemUsage(vmpeak,vmhwm);
  std::cerr<<"r Producer's VmPeak = "   <<vmpeak <<std::endl;
  std::cerr<<"r Producer's VmHWM = "    <<vmhwm  <<std::endl;
}



//Preparer divides up the input raster file into tiles which can be processed
//independently by the Consumers. Since the tileing may be done on-the-fly or
//rely on preparation the user has done, the Preparer routine knows how to deal
//with both. Once assemebled, the collection of jobs is passed off to Producer,
//which is agnostic as to the original form of the jobs and handles
//communication and solution assembly.
void Preparer(
  std::string many_or_one,
  const std::string retention,
  const std::string input_file,
  const std::string output_name,
  int bwidth,
  int bheight,
  int flipH,
  int flipV,
  std::string analysis
){
  Timer timer_overall;
  timer_overall.start();

  TileGrid tiles;
  std::string  filename;
  GDALDataType file_type;        //All tiles must have a common file_type
  TileInfo *reptile = nullptr; //Pointer to a representative tile

  std::string output_layout_name = output_name;
  if(output_name.find("%f")!=std::string::npos){
    output_layout_name.replace(output_layout_name.find("%f"), 2, "layout");
  } else if(output_name.find("%n")!=std::string::npos){
    output_layout_name.replace(output_layout_name.find("%n"), 2, "layout");
  } else { //Should never happen
    std::cerr<<"E Outputname for mode-many must contain '%f' or '%n'!"<<std::endl;
    throw std::runtime_error("Outputname for mode-many must contain '%f' or '%n'!");
  }
  LayoutfileWriter lfout(output_layout_name);

  if(many_or_one=="many"){
    int32_t tile_width     = -1; //Width of 1st tile. All tiles must equal this
    int32_t tile_height    = -1; //Height of 1st tile, all tiles must equal this
    long    cell_count     = 0;
    int     not_null_tiles = 0;
    std::vector<double> tile_geotransform(6);

    LayoutfileReader lf(input_file);

    while(lf.next()){
      if(lf.newRow()){ //Add a row to the grid of tiles
        tiles.emplace_back();
        lfout.addRow();
      }

      if(lf.isNullTile()){
        tiles.back().emplace_back();
        lfout.addEntry(""); //Add a null tile to the output
        continue;
      }

      not_null_tiles++;

      if(tile_height==-1){
        //Retrieve information about this tile. All tiles must have the same
        //dimensions, which we could check here, but opening and closing
        //thousands of files is expensive. Therefore, we rely on the user to
        //check this beforehand if they want to. We will, however, verify that
        //things are correct in Consumer() as we open the files for reading.
        try{
          getGDALDimensions(lf.getFullPath(),tile_height,tile_width,file_type,tile_geotransform.data());
        } catch (...) {
          std::cerr<<"E Error getting file information from '"<<lf.getFullPath()<<"'!"<<std::endl;
          CommAbort(-1); //TODO
        }
      }

      cell_count += tile_width*tile_height;

      std::string this_retention = retention;
      if(retention.find("%f")!=std::string::npos){
        this_retention.replace(this_retention.find("%f"), 2, lf.getBasename());
      } else if(retention.find("%n")!=std::string::npos){
        this_retention.replace(this_retention.find("%n"), 2, lf.getGridLocName());
      } else if(retention[0]=='@') {
        this_retention = retention;
      } else { //Should never happen
        std::cerr<<"E Outputname for mode-many must contain '%f' or '%n'!"<<std::endl;
        throw std::runtime_error("Outputname for mode-many must contain '%f' or '%n'!");
      }

      std::string this_output_name = output_name;
      if(output_name.find("%f")!=std::string::npos){
        this_output_name.replace(this_output_name.find("%f"), 2, lf.getBasename());
      } else if(output_name.find("%n")!=std::string::npos){
        this_output_name.replace(this_output_name.find("%n"), 2, lf.getGridLocName());
      } else { //Should never happen
        std::cerr<<"E Outputname for mode-many must contain '%f' or '%n'!"<<std::endl;
        throw std::runtime_error("Outputname for mode-many must contain '%f' or '%n'!");
      }

      tiles.back().emplace_back(
        lf.getFullPath(),
        this_output_name,
        this_retention,
        lf.getX(),
        lf.getY(),
        0,
        0,
        tile_width,
        tile_height,
        true,
        analysis
      );

      //Get a representative tile, if we don't already have one
      if(reptile==nullptr)
        reptile = &tiles.back().back();

      lfout.addEntry(this_output_name);

      //Flip tiles if the geotransform demands it
      if(tile_geotransform[1]<0)
        tiles.back().back().flip ^= FLIP_HORZ;
      if(tile_geotransform[5]>0)
        tiles.back().back().flip ^= FLIP_VERT;

      //Flip (or reverse the above flip!) if the user demands it
      if(flipH)
        tiles.back().back().flip ^= FLIP_HORZ;
      if(flipV)
        tiles.back().back().flip ^= FLIP_VERT;
    }

    std::cerr<<"c Loaded "<<tiles.size()<<" rows each of which had "<<tiles[0].size()<<" columns."<<std::endl;
    std::cerr<<"m Total cells to be processed = "<<cell_count<<std::endl;
    std::cerr<<"m Number of tiles which were not null = "<<not_null_tiles<<std::endl;

  } else if(many_or_one=="one") {
    int32_t total_height;
    int32_t total_width;

    //Get the total dimensions of the input file
    try {
      getGDALDimensions(input_file, total_height, total_width, file_type, NULL);
    } catch (...) {
      std::cerr<<"E Error getting file information from '"<<input_file<<"'!"<<std::endl;
      CommAbort(-1); //TODO
    }

    //If the user has specified -1, that implies that they want the entire
    //dimension of the raster along the indicated axis to be processed within a
    //single job.
    if(bwidth==-1)
      bwidth  = total_width;
    if(bheight==-1)
      bheight = total_height;

    std::cerr<<"m Total width =  "<<total_width <<"\n";
    std::cerr<<"m Total height = "<<total_height<<"\n";
    std::cerr<<"m Block width =  "<<bwidth      <<"\n";
    std::cerr<<"m Block height = "<<bheight     <<std::endl;
    std::cerr<<"m Total cells to be processed = "<<(total_width*total_height)<<std::endl;

    //Create a grid of jobs
    for(int32_t y=0,gridy=0;y<total_height; y+=bheight, gridy++){
      tiles.emplace_back(std::vector<TileInfo>());
      lfout.addRow();
      for(int32_t x=0,gridx=0;x<total_width;x+=bwidth,  gridx++){
        if(retention[0]!='@' && retention.find("%n")==std::string::npos){
          std::cerr<<"E In <one> mode '%n' must be present in the retention path."<<std::endl;
          throw std::invalid_argument("'%n' not found in retention path!");
        }

        if(output_name.find("%n")==std::string::npos){
          std::cerr<<"E In <one> mode '%n' must be present in the output path."<<std::endl;
          throw std::invalid_argument("'%n' not found in output path!");
        }

        //Used for '%n' formatting
        std::string coord_string = std::to_string(gridx)+"_"+std::to_string(gridy);

        std::string this_retention = retention;
        if(this_retention[0]!='@')
          this_retention.replace(this_retention.find("%n"), 2, coord_string);
        std::string this_output_name = output_name;
        if(this_output_name.find("%n")==std::string::npos){
          std::cerr<<"E Outputname must include '%n' for <one> mode."<<std::endl;
          throw std::runtime_error("Outputname must include '%n' for <one> mode.");
        }
        this_output_name.replace(this_output_name.find("%n"),2,coord_string);

        lfout.addEntry(this_output_name);

        tiles.back().emplace_back(
          input_file,
          this_output_name,
          this_retention,
          gridx,
          gridy,
          x,
          y,
          (total_width-x >=bwidth )?bwidth :total_width -x, //TODO: Check
          (total_height-y>=bheight)?bheight:total_height-y,
          false,
          analysis
        );
      }
    }

  } else {
    std::cout<<"Unrecognised option! Must be 'many' or 'one'!"<<std::endl;
    CommAbort(-1);
  }

  CommBroadcast(&file_type,0);
  timer_overall.stop();
  std::cerr<<"t Preparer time = "<<timer_overall.accumulated()<<" s"<<std::endl;

  if(reptile!=nullptr){
    std::cerr<<"c Flip horizontal = "<<((reptile->flip & FLIP_HORZ)?"YES":"NO")<<std::endl;
    std::cerr<<"c Flip vertical =   "<<((reptile->flip & FLIP_VERT)?"YES":"NO")<<std::endl;
  }
  std::cerr<<"c Input data type = "<<GDALGetDataTypeName(file_type)<<std::endl;

  switch(file_type){
    case GDT_Byte:
      return Producer<uint8_t >(tiles);
    case GDT_UInt16:
      return Producer<uint16_t>(tiles);
    case GDT_Int16:
      return Producer<int16_t >(tiles);
    case GDT_UInt32:
      return Producer<uint32_t>(tiles);
    case GDT_Int32:
      return Producer<int32_t >(tiles);
    case GDT_Float32:
      return Producer<float   >(tiles);
    case GDT_Float64:
      return Producer<double  >(tiles);
    case GDT_CInt16:
    case GDT_CInt32:
    case GDT_CFloat32:
    case GDT_CFloat64:
      std::cerr<<"E Complex types are not supported. Sorry!"<<std::endl;
      CommAbort(-1); //TODO
    case GDT_Unknown:
    default:
      std::cerr<<"E Unrecognised data type: "<<GDALGetDataTypeName(file_type)<<std::endl;
      CommAbort(-1); //TODO
  }
}



int main(int argc, char **argv){
  CommInit(&argc,&argv);

  if(CommRank()==0){
    std::string many_or_one;
    std::string retention;
    std::string input_file;
    std::string output_name;
    int         bwidth    = -1;
    int         bheight   = -1;
    int         flipH     = false;
    int         flipV     = false;

    Timer timer_master;
    timer_master.start();

    std::string analysis = PrintRichdemHeader(argc,argv);

    std::cerr<<"A "<<algname <<std::endl;
    std::cerr<<"C "<<citation<<std::endl;

    std::string help=
    #include "help.txt"
    ;

    try{
      for(int i=1;i<argc;i++){
        if(strcmp(argv[i],"--bwidth")==0 || strcmp(argv[i],"-w")==0){
          if(i+1==argc)
            throw std::invalid_argument("-w followed by no argument.");
          bwidth = std::stoi(argv[i+1]);
          i++;
          continue;
        } else if(strcmp(argv[i],"--bheight")==0 || strcmp(argv[i],"-h")==0){
          if(i+1==argc)
            throw std::invalid_argument("-h followed by no argument.");
          bheight = std::stoi(argv[i+1]);
          i++;
          continue;
        } else if(strcmp(argv[i],"--help")==0){
          std::cerr<<help<<std::endl;
          int good_to_go=0;
          CommBroadcast(&good_to_go,0);
          CommFinalize();
          return -1;
        } else if(strcmp(argv[i],"--flipH")==0 || strcmp(argv[i],"-H")==0){
          flipH = true;
        } else if(strcmp(argv[i],"--flipV")==0 || strcmp(argv[i],"-V")==0){
          flipV = true;
        } else if(argv[i][0]=='-'){
          throw std::invalid_argument("Unrecognised flag: "+std::string(argv[i]));
        } else if(many_or_one==""){
          many_or_one = argv[i];
        } else if(retention==""){
          retention = argv[i];
        } else if(input_file==""){
          input_file = argv[i];
        } else if(output_name==""){
          output_name = argv[i];
        } else {
          throw std::invalid_argument("Too many arguments.");
        }
      }
      if(many_or_one=="" || retention=="" || input_file=="" || output_name=="")
        throw std::invalid_argument("Too few arguments.");
      if(retention[0]=='@' && !(retention=="@evict" || retention=="@retain"))
        throw std::invalid_argument("Retention must be @evict or @retain or a path.");
      if(many_or_one!="many" && many_or_one!="one")
        throw std::invalid_argument("Must specify many or one.");
      if(CommSize()==1) //TODO: Invoke a special "one-process mode?"
        throw std::invalid_argument("Must run program with at least two processes!");
      if( !((output_name.find("%f")==std::string::npos) ^ (output_name.find("%n")==std::string::npos)) )
        throw std::invalid_argument("Output filename must indicate either file number (%n) or name (%f).");
      if(retention[0]!='@' && retention.find("%n")==std::string::npos && retention.find("%f")==std::string::npos)
        throw std::invalid_argument("Retention filename must indicate file number with '%n' or '%f'.");
      if(retention==output_name)
        throw std::invalid_argument("Retention and output filenames must differ.");
    } catch (const std::invalid_argument &ia){
      std::string output_err;
      if(ia.what()==std::string("stoi"))
        output_err = "Invalid width or height.";
      else
        output_err = ia.what();

      std::cerr<<"parallel_d8_accum.exe [--flipV] [--flipH] [--bwidth #] [--bheight #] <many/one> <retention> <input> <output>"<<std::endl;
      std::cerr<<"\tUse '--help' to show help."<<std::endl;

      std::cerr<<"E "<<output_err<<std::endl;

      int good_to_go=0;
      CommBroadcast(&good_to_go,0);
      CommFinalize();
      return -1;
    }

    int good_to_go = 1;
    std::cerr<<"c Processes = "              <<CommSize()<<std::endl;
    std::cerr<<"c Many or one = "            <<many_or_one<<std::endl;
    std::cerr<<"c Input file = "             <<input_file<<std::endl;
    std::cerr<<"c Retention strategy = "     <<retention <<std::endl;
    std::cerr<<"c Block width = "            <<bwidth    <<std::endl;
    std::cerr<<"c Block height = "           <<bheight   <<std::endl;
    std::cerr<<"c Flip horizontal = "        <<flipH     <<std::endl;
    std::cerr<<"c Flip vertical = "          <<flipV     <<std::endl;

    #ifdef WITH_COMPRESSION
      std::cerr<<"c Cache compression = TRUE"<<std::endl;
    #else
      std::cerr<<"c Cache compression = FALSE"<<std::endl;
    #endif

    CommBroadcast(&good_to_go,0);
    Preparer(many_or_one, retention, input_file, output_name, bwidth, bheight, flipH, flipV, analysis);

    timer_master.stop();
    std::cerr<<"t Total wall-time = "<<timer_master.accumulated()<<" s"<<std::endl;

  } else {
    int good_to_go;
    CommBroadcast(&good_to_go,0);
    if(good_to_go){
      GDALDataType file_type;
      CommBroadcast(&file_type,0);
      switch(file_type){
        case GDT_Byte:
          Consumer<uint8_t >();break;
        case GDT_UInt16:
          Consumer<uint16_t>();break;
        case GDT_Int16:
          Consumer<int16_t >();break;
        case GDT_UInt32:
          Consumer<uint32_t>();break;
        case GDT_Int32:
          Consumer<int32_t >();break;
        case GDT_Float32:
          Consumer<float   >();break;
        case GDT_Float64:
          Consumer<double  >();break;
        default:
          return -1;
      }
    }
  }

  CommFinalize();

  return 0;
}