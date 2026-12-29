#include <stdio.h>
#include <iomanip>
#include <iostream>
#include <string>
#include <fstream>
#include <queue>
#include <algorithm>
#include <time.h>
#include <list>
#include <unordered_map>
#include "perlin.h"

#include <richdem/depressions/depressions.hpp>
#include <richdem/common/Array2D.hpp>
#include <richdem/io/raster.hpp>
#include <stdexcept>


int randomi(int m,int n){
	int pos, dis;
	srand((unsigned)time(NULL));
	if (m == n){
		return m;
	}
	else if (m > n){
		pos = n;
		dis = m - n + 1;
		return rand() % dis + pos;
	}
	else{
		pos = m;
		dis = n - m + 1;
		return rand() % dis + pos;
	}
}



//generate DEM with Perlin Noise 
richdem::Array2D<double> create_perlin_noise_dem(int width,int height){
	richdem::Array2D<double> dem(width,height);
	float fre = (float)randomi(0,512)/10;
	for (int y = 0; y < height; ++y)
	for (int x = 0; x < width; ++x){
		float vec2[] = { x / fre , y/ fre };
		dem(x,y)     = 1000*noise2(vec2);
	}

	return dem;
}

int main(int argc, char* argv[]){
	const int SIZE = 5000;

	auto dem = create_perlin_noise_dem(SIZE,SIZE);

	auto dem2 = dem;

  write_raster("/z/before.tif", dem, {}, "wei2018-test");

  richdem::priority_flood_wei2018(dem);

  richdem::fill_depressions_in_place(dem2);

	write_raster("/z/after_wei.tif", dem, {}, "wei2018-test");
	write_raster("/z/after_richdem.tif", dem2, {}, "wei2018-test");

	dem2.set_no_data(dem.no_data());

	double diff = 0;
	for(int i=0;i<dem.size();i++)
		diff += std::abs(dem(i)-dem2(i));

	std::cout<<"Diff: "<<std::setprecision(20)<<diff<<std::endl;

  std::cout<<"Comparing "<<(int)(dem==dem2)<<std::endl;

	return 0;
}


