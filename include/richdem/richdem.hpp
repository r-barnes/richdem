#pragma once

#include "common/array2d.hpp"
#include "common/constants.hpp"
#include "common/grid_cell.hpp"
#include "common/managed_vector.hpp"
#include "common/memory.hpp"
#include "common/progress_bar.hpp"
#include "common/random.hpp"
#include "common/timer.hpp"
#include "common/version.hpp"

#include "depressions/barnes2014.hpp"
#include "depressions/depressions.hpp"
#include "depressions/lindsay2016.hpp"
#include "depressions/zhou2016.hpp"

#include "flats/flats.hpp"
#include "flats/flat_resolution_dinf.hpp"

#include "flowmet/d8_flowdirs.hpp"
#include "flowmet/dinf_flowdirs.hpp"
#include "flowmet/fairfield1991.hpp"
#include "flowmet/freeman1991.hpp"
#include "flowmet/holmgren1994.hpp"
#include "flowmet/ocallaghan1984.hpp"
#include "flowmet/orlandini2003.hpp"
#include "flowmet/quinn1991.hpp"
#include "flowmet/seibert2007.hpp"
#include "flowmet/tarboton1997.hpp"

#include "methods/d8_methods.hpp"
#include "methods/dinf_methods.hpp"
#include "methods/flow_accumulation.hpp"
#include "methods/flow_accumulation_generic.hpp"
#include "methods/strahler.hpp"
#include "methods/terrain_attributes.hpp"

#ifdef USEGDAL
#include "common/gdal.hpp"
#endif
