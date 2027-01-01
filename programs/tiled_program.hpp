/**
  @file
  @brief A command-line program which applies a tiled algorithm to rasters using MPI

  An algorithm is a class template whose parameter is the type of the input's cells.
  Each object handles one tile:

      template<class T>
      struct Algorithm {
        using Summary  = ...;  //Sent from each tile to process 0
        using Solution = ...;  //Sent from process 0 to each tile

        //Process a tile on its own. The object may hold on to whatever it'll need later.
        Summary summarize(Array2D<T> input);

        //Use the summaries of all of the tiles to find the solution for each of them.
        //Tiles are in row-major order. Missing tiles have default-constructed summaries.
        static std::vector<Solution> solve(const std::vector<Summary> &tiles, int grid_width);

        //Finish the tile. Returns an Array2D to write to the output.
        auto finish(const Solution &solution);

        //Call `f` on each Array2D held between summarize() and finish()
        template<class F> void for_grids(F f);
      };

  If tiles are evicted, their inputs are read again and summarize() is repeated in order to
  recover what the object held. If that's a waste of time, the algorithm can have

        //Do whatever summarize() does to the object, but without making a summary
        void reload(Array2D<T> input);

  Some algorithms need to consult the other tiles several times. These also have

        //How many times solve() is needed. This may depend on the program's options, but
        //must be the same for all tiles.
        static int rounds();

        //Use the solution of a round (0 is the first) to make the summary for the next
        Summary proceed(int round, const Solution &solution);

        //As above, but for a particular round
        static std::vector<Solution> solve(int round, const std::vector<Summary> &tiles, int grid_width);

  finish() is given the solution of the last round.

      int main(int argc, char **argv){
        return run_tiled_program<Algorithm>(argc, argv, "Name of algorithm", "Citation");
      }

  Each process summarizes its own tiles, process 0 solves, and then each process
  finishes its own tiles. If there are several rounds, this happens repeatedly.
*/
#pragma once

#include <richdem/common/array2d.hpp>
#include <richdem/common/communication.hpp>
#include <richdem/common/layoutfile.hpp>
#include <richdem/common/memory.hpp>
#include <richdem/common/timer.hpp>
#include <richdem/common/version.hpp>
#include <richdem/io/raster.hpp>

//Compresses the files in which intermediate results are stored
#ifdef WITH_COMPRESSION
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#endif

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace richdem {

namespace tiled_program {

///Indicates that the program was run incorrectly
struct UsageError : public std::runtime_error {
  using std::runtime_error::runtime_error;
};

///An option which only one of the programs has
struct Flag {
  std::string name;       ///< Including the leading dashes
  std::string value;      ///< What to call the flag's value in the help; empty if it doesn't take one
  std::string help;
  std::function<void(const std::string&)> set; ///< Called with the value. Throws UsageError if it's invalid.
};

///Whether an algorithm needs more than one round
template<class A, class = void>
struct HasRounds : std::false_type {};
template<class A>
struct HasRounds<A, std::void_t<decltype(A::rounds())>> : std::true_type {};

///Whether an algorithm can recover from being evicted without repeating summarize()
template<class A, class T, class = void>
struct HasReload : std::false_type {};
template<class A, class T>
struct HasReload<A, T, std::void_t<decltype(std::declval<A&>().reload(std::declval<Array2D<T>>()))>> : std::true_type {};

struct Options {
  bool help           = false;
  bool flip_x         = false;
  bool flip_y         = false;
  int64_t tile_width  = -1; ///< -1 indicates the width of the raster
  int64_t tile_height = -1; ///< -1 indicates the height of the raster
  bool many           = false;
  std::string retention;
  std::string input;
  std::string output;
};

///Where to find a tile and where to put the results
struct Tile {
  size_t position;                    ///< Position in the grid of tiles, in row-major order
  std::string input;
  std::optional<RasterWindow> window; ///< If absent, the tile is the whole raster
  std::string output;
  std::string cache;                  ///< Prefix of files for intermediate results
};

struct TileGrid {
  std::vector<Tile> tiles; ///< Doesn't include missing tiles
  int grid_width  = 0;
  int grid_height = 0;
  GDALDataType dtype = GDT_Unknown;
};

inline bool contains(const std::string &s, const std::string &part){
  return s.find(part)!=std::string::npos;
}

inline Options parse_options(const int argc, char **argv, const std::vector<Flag> &flags){
  Options ret;
  std::vector<std::string> positional;

  const auto size = [&](const int i){
    if(i>=argc){
      throw UsageError("'"+std::string(argv[i-1])+"' must be followed by a number.");
    }
    size_t used = 0;
    int64_t val = 0;
    try {
      val = std::stoll(argv[i], &used);
    } catch (const std::logic_error &){}
    if(used==0 || argv[i][used]!='\0' || (val<1 && val!=-1)){
      throw UsageError("Tile dimensions must be positive numbers or -1, not '"+std::string(argv[i])+"'.");
    }
    return val;
  };

  for(int i=1;i<argc;i++){
    const std::string arg = argv[i];
    const auto flag = std::find_if(flags.begin(), flags.end(), [&](const Flag &f){ return f.name==arg; });
    if(flag!=flags.end()){
      if(!flag->value.empty() && ++i>=argc){
        throw UsageError("'"+arg+"' must be followed by a value.");
      }
      flag->set(argv[i]);
    } else if(arg=="--help"){
      ret.help = true;
    } else if(arg=="--bwidth" || arg=="-w"){
      ret.tile_width = size(++i);
    } else if(arg=="--bheight" || arg=="-h"){
      ret.tile_height = size(++i);
    } else if(arg=="--flipH" || arg=="-H"){
      ret.flip_x = true;
    } else if(arg=="--flipV" || arg=="-V"){
      ret.flip_y = true;
    } else if(!arg.empty() && arg[0]=='-'){
      throw UsageError("Unrecognised flag '"+arg+"'.");
    } else {
      positional.push_back(arg);
    }
  }

  if(ret.help){
    return ret;
  }

  if(positional.size()!=4){
    throw UsageError("Expected 4 arguments, but got "+std::to_string(positional.size())+".");
  }
  if(positional[0]!="many" && positional[0]!="one"){
    throw UsageError("Must specify 'many' or 'one'.");
  }

  ret.many      = positional[0]=="many";
  ret.retention = positional[1];
  ret.input     = positional[2];
  ret.output    = positional[3];

  const auto check_format = [&](const std::string &format, const std::string &name){
    if(contains(format, "%n")==contains(format, "%f")){
      throw UsageError("The "+name+" must contain either '%n' or '%f'.");
    }
    if(contains(format, "%f") && !ret.many){
      throw UsageError("The "+name+" can only contain '%f' in <many> mode. Use '%n'.");
    }
  };
  check_format(ret.output, "output");
  if(!ret.retention.empty() && ret.retention[0]=='@'){
    if(ret.retention!="@evict" && ret.retention!="@retain"){
      throw UsageError("The retention must be '@evict', '@retain', or a path.");
    }
  } else {
    check_format(ret.retention, "retention path");
  }
  if(ret.retention==ret.output){
    throw UsageError("The retention path and output must differ.");
  }

  return ret;
}

///Replace '%n' with a tile's coordinates or '%f' with the name of its file
inline std::string fill_template(std::string text, const std::string &coordinates, const std::string &name){
  const auto n = text.find("%n");
  if(n!=std::string::npos){
    return text.replace(n, 2, coordinates);
  }
  const auto f = text.find("%f");
  if(f!=std::string::npos){
    return text.replace(f, 2, name);
  }
  return text;
}

///List the tiles. Every process does this for itself and gets the same answer.
inline TileGrid find_tiles(const Options &options){
  TileGrid ret;

  const auto add = [&](const int x, const int y, const std::string &input, const std::optional<RasterWindow> &window){
    const auto coordinates = std::to_string(x)+"_"+std::to_string(y);
    const auto name        = get_base_name(input);
    ret.tiles.push_back({
      static_cast<size_t>(y)*ret.grid_width+x, input, window,
      fill_template(options.output, coordinates, name), fill_template(options.retention, coordinates, name)
    });
  };

  if(options.many){
    std::map<std::pair<int,int>, std::string> files; //By row and then column
    LayoutfileReader lf(options.input);
    while(lf.next()){
      ret.grid_width  = std::max(ret.grid_width,  lf.get_x()+1);
      ret.grid_height = std::max(ret.grid_height, lf.get_y()+1);
      if(!lf.is_null_tile()){
        files[{lf.get_y(), lf.get_x()}] = lf.get_full_path();
      }
    }
    if(files.empty()){
      throw std::runtime_error("The layout file doesn't list any tiles!");
    }
    for(const auto &[position, file]: files)
      add(position.second, position.first, file, std::nullopt);
    ret.dtype = read_raster_info(ret.tiles.front().input).dtype;
  } else {
    const auto info   = read_raster_info(options.input);
    const auto width  = options.tile_width ==-1 ? info.width  : std::min(options.tile_width,  info.width);
    const auto height = options.tile_height==-1 ? info.height : std::min(options.tile_height, info.height);
    ret.grid_width    = (info.width -1)/width +1;
    ret.grid_height   = (info.height-1)/height+1;
    ret.dtype         = info.dtype;
    for(int y=0;y<ret.grid_height;y++)
    for(int x=0;x<ret.grid_width;x++)
      add(x, y, options.input, RasterWindow{
        x*width, y*height, std::min(width, info.width-x*width), std::min(height, info.height-y*height)
      });
  }

  return ret;
}

///Write a layout file which describes the output
inline void write_layout(const Options &options, const TileGrid &grid){
  std::vector<std::string> outputs(static_cast<size_t>(grid.grid_width)*grid.grid_height);
  for(const auto &tile: grid.tiles)
    outputs[tile.position] = tile.output;
  LayoutfileWriter lf(fill_template(options.output, "layout", "layout"));
  for(size_t i=0;i<outputs.size();i++){
    if(i%grid.grid_width==0){
      lf.add_row();
    }
    lf.add_entry(outputs[i]);
  }
}

///Write a grid to a file which only this program reads
template<class T>
void save_cache(const std::string &filename, const Array2D<T> &grid){
  std::ofstream file(filename, std::ios::binary);
  {
    #ifdef WITH_COMPRESSION
      boost::iostreams::filtering_ostream out;
      out.push(boost::iostreams::zlib_compressor());
      out.push(file);
    #else
      auto &out = file;
    #endif
    const int64_t size[2]     = {grid.width(), grid.height()};
    const uint8_t has_no_data = grid.has_no_data();
    const T no_data           = has_no_data ? grid.no_data() : T();
    out.write(reinterpret_cast<const char*>(size), sizeof(size));
    out.write(reinterpret_cast<const char*>(&has_no_data), sizeof(has_no_data));
    out.write(reinterpret_cast<const char*>(&no_data), sizeof(no_data));
    out.write(reinterpret_cast<const char*>(grid.data()), static_cast<std::streamsize>(grid.size())*sizeof(T));
  }
  file.close();
  if(!file){
    throw std::runtime_error("Could not write intermediate results to '"+filename+"'!");
  }
}

///Read a grid written by save_cache() and delete the file
template<class T>
void load_cache(const std::string &filename, Array2D<T> &grid){
  {
    std::ifstream file(filename, std::ios::binary);
    #ifdef WITH_COMPRESSION
      boost::iostreams::filtering_istream in;
      in.push(boost::iostreams::zlib_decompressor());
      in.push(file);
    #else
      auto &in = file;
    #endif
    int64_t size[2] = {0, 0};
    uint8_t has_no_data;
    T no_data;
    in.read(reinterpret_cast<char*>(size), sizeof(size));
    in.read(reinterpret_cast<char*>(&has_no_data), sizeof(has_no_data));
    in.read(reinterpret_cast<char*>(&no_data), sizeof(no_data));
    if(in){
      grid.resize(size[0], size[1]);
      if(has_no_data){
        grid.set_no_data(no_data);
      } else {
        grid.clear_no_data();
      }
      in.read(reinterpret_cast<char*>(grid.data()), static_cast<std::streamsize>(grid.size())*sizeof(T));
    }
    if(!in){
      throw std::runtime_error("Could not read intermediate results from '"+filename+"'!");
    }
  }
  std::remove(filename.c_str());
}

///Call `f(filename, grid)` for each grid which an algorithm holds on to
template<class A, class F>
void for_caches(const Tile &tile, A &algorithm, const F f){
  int i = 0;
  algorithm.for_grids([&](auto &grid){ f(tile.cache+std::to_string(i++)+".dat", grid); });
}

///Flips the tile so that its first row is the northernmost and its first column is the
///westernmost, or undoes this
template<class T>
void flip(Array2D<T> &grid, const bool flip_x, const bool flip_y){
  if(flip_x){
    grid.flip_horz();
  }
  if(flip_y){
    grid.flip_vert();
  }
}

template<class Algorithm, class T>
void run(Communicator &comm, const Options &options, const TileGrid &grid, const std::string &command){
  Timer calc, io, overall;
  overall.start();

  const auto report = [&](const std::string &stage){
    const auto calc_total = comm.reduce(calc.accumulated(), MPI_SUM);
    const auto io_total   = comm.reduce(io.accumulated(),   MPI_SUM);
    if(comm.rank()==0){
      std::cerr<<"t "<<stage<<" total calc time = "<<calc_total<<" s"<<std::endl;
      std::cerr<<"t "<<stage<<" total IO time = "  <<io_total  <<" s"<<std::endl;
    }
    calc.reset();
    io.reset();
  };

  ///One of this process's tiles
  struct Work {
    const Tile &tile;
    RasterMetadata meta;
    bool flip_x = false;
    bool flip_y = false;
    Algorithm algorithm;
    std::vector<typename Algorithm::Solution> solutions; //From each round so far
  };
  std::vector<Work> work;

  const auto read = [&](Work &w){
    io.start();
    auto raster = read_raster<T>(w.tile.input, w.tile.window);
    w.meta      = std::move(raster.meta);
    if(options.many){
      if(read_raster_info(w.tile.input).dtype!=grid.dtype){
        throw std::runtime_error("'"+w.tile.input+"' has a different data type than the first tile!");
      }
      const auto &gt = w.meta.geotransform;
      w.flip_x = options.flip_x != (gt && (*gt)[1]<0);
      w.flip_y = options.flip_y != (gt && (*gt)[5]>0);
      flip(raster.grid, w.flip_x, w.flip_y);
    }
    io.stop();
    return std::move(raster.grid);
  };
  const auto summarize = [&](Work &w){
    auto input = read(w);
    calc.start();
    auto summary = w.algorithm.summarize(std::move(input));
    calc.stop();
    return summary;
  };

  //Set aside or recover what an algorithm holds on to while other tiles are processed
  const auto put_away = [&](Work &w){
    if(options.retention=="@retain"){
      return;
    }
    if(options.retention!="@evict"){
      io.start();
      for_caches(w.tile, w.algorithm, [](const std::string &filename, const auto &g){ save_cache(filename, g); });
      io.stop();
    }
    w.algorithm = Algorithm(); //Free its memory
  };
  const auto proceed = [&](Work &w, const int round){
    if constexpr(HasRounds<Algorithm>::value){
      calc.start();
      auto summary = w.algorithm.proceed(round, w.solutions[round]);
      calc.stop();
      return summary;
    } else {
      (void)w; (void)round;
      return typename Algorithm::Summary();
    }
  };
  const auto take_out = [&](Work &w){
    if(options.retention=="@evict"){
      if constexpr(HasReload<Algorithm, T>::value){
        auto input = read(w);
        calc.start();
        w.algorithm.reload(std::move(input));
        calc.stop();
      } else {
        summarize(w);
      }
      for(int round=0;round+1<static_cast<int>(w.solutions.size());round++)
        proceed(w, round);
    } else if(options.retention!="@retain"){
      io.start();
      for_caches(w.tile, w.algorithm, [](const std::string &filename, auto &g){ load_cache(filename, g); });
      io.stop();
    }
  };

  int rounds = 1;
  if constexpr(HasRounds<Algorithm>::value){
    rounds = Algorithm::rounds();
  }

  //Summarize tiles
  std::vector<typename Algorithm::Summary> summaries;
  for(const auto i: comm.my_items(grid.tiles.size())){
    work.push_back({grid.tiles[i]});
    summaries.push_back(summarize(work.back()));
    put_away(work.back());
  }
  report("First stage");

  for(int round=0;round<rounds;round++){
    if(round>0){
      summaries.clear();
      for(auto &w: work){
        take_out(w);
        summaries.push_back(proceed(w, round-1));
        put_away(w);
      }
      report("Round "+std::to_string(round+1));
    }

    //Solve for the effects of tiles on each other
    summaries = comm.gather(std::move(summaries), grid.tiles.size());
    std::vector<typename Algorithm::Solution> solutions;
    if(comm.rank()==0){
      calc.start();
      std::vector<typename Algorithm::Summary> all(static_cast<size_t>(grid.grid_width)*grid.grid_height);
      for(size_t i=0;i<summaries.size();i++)
        all[grid.tiles[i].position] = std::move(summaries[i]);
      std::vector<typename Algorithm::Solution> solved;
      if constexpr(HasRounds<Algorithm>::value){
        solved = Algorithm::solve(round, all, grid.grid_width);
      } else {
        solved = Algorithm::solve(all, grid.grid_width);
      }
      for(const auto &tile: grid.tiles)
        solutions.push_back(std::move(solved.at(tile.position)));
      calc.stop();
    }
    report("Solver");
    solutions = comm.scatter(std::move(solutions), grid.tiles.size());

    for(size_t i=0;i<work.size();i++){
      //Only evicted tiles need to repeat earlier rounds
      if(options.retention!="@evict" && round>0){
        work[i].solutions.back() = typename Algorithm::Solution();
      }
      work[i].solutions.push_back(std::move(solutions[i]));
    }
  }

  //Finish tiles
  for(auto &w: work){
    take_out(w);
    calc.start();
    auto result = w.algorithm.finish(w.solutions.back());
    calc.stop();
    io.start();
    flip(result, w.flip_x, w.flip_y);
    write_raster(w.tile.output, result, w.meta, command);
    io.stop();
    w.algorithm = Algorithm(); //Free its memory
  }
  report("Second stage");

  overall.stop();
  long vmpeak = 0;
  long vmhwm  = 0;
  process_mem_usage(vmpeak, vmhwm);
  const auto sent = comm.reduce(comm.bytes_sent(), MPI_SUM);
  const auto peak = comm.reduce(vmhwm, MPI_MAX);
  if(comm.rank()==0){
    std::cerr<<"n Communication = "         <<sent<<" B"<<std::endl;
    std::cerr<<"r Peak process memory = "   <<peak<<" kB"<<std::endl;
    std::cerr<<"t Total wall-time = "       <<overall.accumulated()<<" s"<<std::endl;
  }
}

///Run the algorithm on cells of type T
template<template<class> class Algorithm, class T>
void run_as(Communicator &comm, const Options &options, const TileGrid &grid, const std::string &command){
  run<Algorithm<T>, T>(comm, options, grid, command);
}

inline const char *HELP =
#include "help.txt"
;

}

template<template<class> class Algorithm>
int run_tiled_program(
  int argc, char **argv, const std::string &name, const std::string &citation, const std::vector<tiled_program::Flag> &flags = {}
){
  using namespace tiled_program;

  Communicator comm(argc, argv);
  const bool is_main = comm.rank()==0;

  //All of the processes get the same arguments, so they all come to the same conclusion
  Options options;
  try {
    options = parse_options(argc, argv, flags);
  } catch (const UsageError &e){
    if(is_main){
      std::cerr<<"E "<<e.what()<<"\nUse '--help' to show help."<<std::endl;
    }
    return 1;
  }
  if(options.help){
    if(is_main){
      std::cout<<name<<"\n"<<citation<<"\n\n"<<HELP<<std::endl;
      if(!flags.empty()){
        std::cout<<"Options for this program:\n";
      }
      for(const auto &f: flags)
        std::cout<<"  "<<f.name<<(f.value.empty() ? "" : " <"+f.value+">")<<"\n      "<<f.help<<"\n";
    }
    return 0;
  }

  try {
    std::string command;
    for(int i=0;i<argc;i++)
      command += (i>0 ? " " : "")+std::string(argv[i]);

    const auto grid = find_tiles(options);
    if(is_main){
      print_richdem_header(argc, argv);
      std::cerr<<"A "<<name    <<std::endl;
      std::cerr<<"C "<<citation<<std::endl;
      std::cerr<<"c Processes = "         <<comm.size()<<std::endl;
      std::cerr<<"c Retention strategy = "<<options.retention<<std::endl;
      std::cerr<<"c Input data type = "   <<GDALGetDataTypeName(grid.dtype)<<std::endl;
      std::cerr<<"m Tiles = "             <<grid.tiles.size()<<" in a grid of "<<grid.grid_width<<"x"<<grid.grid_height<<std::endl;
      write_layout(options, grid);
    }

    switch(grid.dtype){
      case GDT_Byte:    run_as<Algorithm, uint8_t >(comm, options, grid, command); break;
      case GDT_UInt16:  run_as<Algorithm, uint16_t>(comm, options, grid, command); break;
      case GDT_Int16:   run_as<Algorithm, int16_t >(comm, options, grid, command); break;
      case GDT_UInt32:  run_as<Algorithm, uint32_t>(comm, options, grid, command); break;
      case GDT_Int32:   run_as<Algorithm, int32_t >(comm, options, grid, command); break;
      case GDT_Float32: run_as<Algorithm, float   >(comm, options, grid, command); break;
      case GDT_Float64: run_as<Algorithm, double  >(comm, options, grid, command); break;
      default:
        throw std::runtime_error("Rasters of type "+std::string(GDALGetDataTypeName(grid.dtype))+" aren't supported!");
    }
  } catch (const std::exception &e){
    std::cerr<<"E Process "<<comm.rank()<<": "<<e.what()<<std::endl;
    comm.abort();
  }
  return 0;
}

}
