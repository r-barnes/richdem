import numpy as np
import richdem as rd

# Generate a random landscape based on Perlin noise
dem = rd.perlin_terrain(20, 20)

# Water which reaches the edge of the landscape is lost to the ocean
ocean = np.ones(dem.shape, dtype=bool)
ocean[1:-1, 1:-1] = False

hierarchy = rd.depression_hierarchy(dem, ocean)

water_depth = np.zeros(dem.shape)

# A simple model of progressively adding water and redistributing it
for t in range(10):
    # Make it rain uniformly across the landscape
    water_depth += 0.01
    # Move the water into depressions
    water_depth = rd.fill_spill_merge(dem, hierarchy, water_depth)

rd.show(water_depth, vmin=0, vmax=0.175)
