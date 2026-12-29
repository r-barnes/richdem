#include <richdem/common/version.hpp>
#include <richdem/common/layoutfile.hpp>
#include <richdem/common/array2d.hpp>
#include <richdem/common/constants.hpp>
#include <richdem/common/timer.hpp>
#include <richdem/tiled/a2array2d.hpp>
#include <queue>
#include <unordered_set>
#include <iomanip>
#include <iostream>
#include <csignal>
#include <stdexcept>

using namespace richdem;

typedef uint8_t flowdirs_t;

template<class T>
void process_flat(
  A2Array2D<T>          &dem,
  A2Array2D<flowdirs_t> &fds,
  const int x0,
  const int y0
){
  std::queue< std::pair<int, int> > q;

  const T flat_height = dem(x0,y0);

  q.emplace(x0,y0);
  while(!q.empty()){
    const auto c = q.front();
    q.pop();

    for(int n=1;n<=8;n++){
      const int nx = c.first +dx[n];
      const int ny = c.second+dy[n];

      if(!dem.in_grid(nx,ny)){
        continue;
      }
      if(dem.is_edge_cell(nx,ny)){
        continue;
      }
      if(fds(nx,ny)!=NO_FLOW){
        continue;
      }
      if(dem(nx,ny)!=flat_height){
        continue;
      }

      if(dem(nx,ny)<flat_height || dem.is_no_data(nx,ny)){
        fds(c.first,c.second) = n;
        continue;
      }

      fds(nx,ny) = d8_inverse[n];

      if(fds(c.first,c.second)==d8_inverse[fds(nx,ny)]){
        std::cerr<<"Loop formed in flat resolution at ("<<c.first<<","<<c.second<<")"<<std::endl;
      }

      q.emplace(nx,ny);
    }
  }
}

template<class T>
static int d8_edge_flow(const A2Array2D<T> &elevations, const int x, const int y){
  if(x==0 && y==0){
    return 2;
  } else if(x==0 && y==elevations.width()-1){
    return 8;
  } else if(x==elevations.width()-1 && y==0){
    return 4;
  } else if(x==elevations.width()-1 && y==elevations.height()-1){
    return 6;
  } else if(x==0){
    return 1;
  } else if(x==elevations.width()-1){
    return 5;
  } else if(y==0){
    return 3;
  } else if(y==elevations.height()-1){
    return 7;
  } else {
    std::cerr<<"Should never reach this point!"<<std::endl;
  }
  throw std::runtime_error("Requested edge direction not on an edge!");
}


template<class T>
void master(std::string layoutfile, int cachesize, std::string tempfile_name, std::string output_filename, std::string flip_style){
  Timer total_time;
  total_time.start();

  std::string temp_fds_name = tempfile_name;
  temp_fds_name.replace(temp_fds_name.find("%f"), 2, "%f-fds");

  A2Array2D<T>          dem(layoutfile,cachesize);

  if(flip_style=="fliph" || flip_style=="fliphv"){
    dem.flipH = true;
  }
  if(flip_style=="flipv" || flip_style=="fliphv"){
    dem.flipV = true;
  }

  dem.print_stamp(5);

  A2Array2D<flowdirs_t> fds(temp_fds_name,dem,cachesize);

  fds.set_no_data(FLOWDIR_NO_DATA);
  fds.set_all(NO_FLOW);

  int processed_cells = 0;
  int processed_tiles = 0;

  for(int32_t ty=0;ty<dem.height_in_tiles();ty++)
  for(int32_t tx=0;tx<dem.width_in_tiles(); tx++){
    if(dem.is_null_tile(tx,ty)){
      continue;
    }

    double est_total_time = (total_time.lap()/(double)processed_tiles)*(double)dem.not_null_tiles();
    double time_left      = est_total_time-total_time.lap();
    std::cerr<<"p Processed: "<<processed_tiles<<" of "<<dem.not_null_tiles()<<" tiles "
             <<time_left<<"s/"<<est_total_time<<"s ("<<(time_left/3600)<<"hr/"<<(est_total_time/3600)<<"hr)"<<std::endl;

    processed_tiles++;

    for(int py=0;py<dem.tile_height(tx,ty);py++)
    for(int px=0;px<dem.tile_width(tx,ty); px++){

      const int y = ty*dem.std_tile_height()+py;
      const int x = tx*dem.std_tile_width() +px;

      processed_cells++;

      if(fds(tx,ty,px,py)!=NO_FLOW){
        continue;
      }

      if(dem.is_no_data(tx,ty,px,py)){
        fds(tx,ty,px,py) = FLOWDIR_NO_DATA;
        continue;
      }

      const auto myelev = dem(tx,ty,px,py);

      bool    drains       = false;
      bool    has_flat     = false;
      uint8_t nlowest      = 0;
      T       nlowest_elev = std::numeric_limits<T>::max();
      for(int n=1;n<=8;n++){
        const int nx = x+dx[n];
        const int ny = y+dy[n];
        if(!dem.in_grid(nx,ny) || dem.is_no_data(nx,ny)){
          drains       = true;
          nlowest_elev = std::numeric_limits<T>::lowest();
          nlowest      = n;
          continue;
        }

        const auto nelev = dem(nx,ny);

        if(nelev==myelev){
          has_flat = true;
        } else if(nelev<myelev && nelev<nlowest_elev){
          drains       = true;
          nlowest_elev = nelev;
          nlowest      = n;
        }
      }

      if(nlowest!=0){
        fds(tx,ty,px,py) = nlowest;
        int nx = x+dx[nlowest];
        int ny = y+dy[nlowest];
        if(fds.in_grid(nx,ny) && fds(nx,ny)==d8_inverse[nlowest]){
          std::cerr<<"Two cell loop detected!"<<std::endl;
        }
      }

      if(dem.is_edge_cell(x,y)){
        fds(tx,ty,px,py) = d8_edge_flow(dem,x,y);
      }

      if(drains && has_flat){
        process_flat(dem,fds,x,y);
      }
    }
  }

  // int no_flows = 0;
  // int loops    = 0;
  // for(int32_t ty=0;ty<dem.height_in_tiles();ty++)
  // for(int32_t tx=0;tx<dem.width_in_tiles(); tx++)
  // for(int py=0;py<dem.tile_height(tx,ty);py++)
  // for(int px=0;px<dem.tile_width(tx,ty); px++){

  //   const int y = ty*dem.std_tile_height()+py;
  //   const int x = tx*dem.std_tile_width() +px;

  //   auto my_fd = fds(tx,ty,px,py);
  //   if(my_fd==NO_FLOW){
  //     no_flows++;
  //     continue;
  //   }

  //   int nx = x+dx[my_fd];
  //   int ny = y+dy[my_fd];
  //   if(fds.in_grid(nx,ny) && my_fd==d8_inverse[fds(nx,ny)])
  //     loops++;
  // }
  // std::cerr<<"Found "<<loops<<" loops."<<std::endl;
  // std::cerr<<"Found "<<no_flows<<" cells with no flow."<<std::endl;

  fds.print_stamp(5); //TODO

  std::cerr<<"p Saving results..."<<std::endl;
  fds.save_gdal(output_filename);

  total_time.stop();

  std::cerr<<"m Processed cells = "<<processed_cells<<std::endl;

  std::cerr<<"t Total time = "<<total_time.accumulated()<<" s ("<<(total_time.accumulated()/3600)<<"hr)"<<std::endl;

  std::cerr<<"m dem evictions = "<<dem.get_evictions()<<std::endl;
  std::cerr<<"m fds evictions = "<<fds.get_evictions()<<std::endl;
}

int main(int argc, char **argv){
  std::string analysis = print_richdem_header(argc,argv);
  std::cerr<<"A Tiled Flat Resolution (Greedy Resolution)"<<std::endl;
  std::cerr<<"C Barnes, R. 2016. RichDEM: Terrain Analysis Software. http://github.com/r-barnes/richdem"<<std::endl;
  if(argc!=6){
    std::cerr<<"Syntax: "<<argv[0]<<" <Layout File> <Cache size> <Temp Files> <Output Files> <noflip/fliph/flipv/fliphv>"<<std::endl;
    std::cerr<<"\tor use 'table' for cache size"<<std::endl;
    return -1;
  }
  auto file_type         = peek_layout_type(argv[1]);
  std::string flip_style = argv[5];

  if(argv[2]==std::string("table")){
    long dtype_size = GDALGetDataTypeSizeBytes(file_type);
    long tile_size  = peek_layout_tile_size(argv[1]);
    for(int i=2;i<500;i++)
      std::cerr<<std::setw(2)<<i<<"  "<<((dtype_size+sizeof(flowdirs_t))*tile_size*i/1000000.0)<<" MB"<<std::endl;
    return -1;
  }

  int cachesize = std::stoi(argv[2]);
  std::string tempfile_name(argv[3]);
  std::string output_filename(argv[4]);

  switch(file_type){
    case GDT_Byte:
      master<uint8_t >(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    case GDT_UInt16:
      master<uint16_t>(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    case GDT_Int16:
      master<int16_t >(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    case GDT_UInt32:
      master<uint32_t>(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    case GDT_Int32:
      master<int32_t >(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    case GDT_Float32:
      master<float   >(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    case GDT_Float64:
      master<double  >(argv[1],cachesize,tempfile_name,output_filename,flip_style);break;
    default:
      std::cerr<<"Unrecognised data type!"<<std::endl;
      return -1;
  }

  return 0;
}