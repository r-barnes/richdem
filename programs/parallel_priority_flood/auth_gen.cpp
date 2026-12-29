#include <richdem/common/Array2D.hpp>
#include <richdem/depressions/Barnes2014.hpp>
#include <richdem/io/raster.hpp>

#include <cstdlib>
#include <iostream>
#include <string>

using namespace richdem;

template<class T>
int perform_algorithm(std::string filename, std::string output){
  auto raster = read_raster<T>(filename);

  priority_flood_barnes2014<Topology::D8>(raster.grid);

  write_raster(output, raster.grid, raster.meta, "auth_gen.exe "+filename+" "+output);

  return 0;
}

int main(int argc, char **argv){
  if(argc!=3){
    std::cerr<<argv[0]<<" <INPUT> <OUTPUT_PREFIX>"<<std::endl;
    return -1;
  }

  switch(peek_gdal_type(argv[1])){
    case GDT_Unknown:
      std::cerr<<"Unrecognised data type: "<<GDALGetDataTypeName(peek_gdal_type(argv[1]))<<std::endl;
      return -1;
    case GDT_Byte:
      return perform_algorithm<uint8_t >(argv[1],argv[2]);
    case GDT_UInt16:
      return perform_algorithm<uint16_t>(argv[1],argv[2]);
    case GDT_Int16:
      return perform_algorithm<int16_t >(argv[1],argv[2]);
    case GDT_UInt32:
      return perform_algorithm<uint32_t>(argv[1],argv[2]);
    case GDT_Int32:
      return perform_algorithm<int32_t >(argv[1],argv[2]);
    case GDT_Float32:
      return perform_algorithm<float   >(argv[1],argv[2]);
    case GDT_Float64:
      return perform_algorithm<double  >(argv[1],argv[2]);
    case GDT_CInt16:
    case GDT_CInt32:
    case GDT_CFloat32:
    case GDT_CFloat64:
      std::cerr<<"Complex types are unsupported. Sorry!"<<std::endl;
      return -1;
    default:
      std::cerr<<"Unrecognised data type: "<<GDALGetDataTypeName(peek_gdal_type(argv[1]))<<std::endl;
      return -1;
  }

  return 0;
}