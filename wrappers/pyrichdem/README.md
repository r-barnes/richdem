RichDEM
=======

RichDEM is a set of high-performance terrain analysis tools for digital elevation
models (DEMs). It can fill and breach depressions, resolve flats, calculate flow
accumulation using a variety of flow metrics, calculate slopes and curvatures, and
model the movement of water with Fill-Spill-Merge.

It accepts and returns ordinary NumPy arrays:

```python
import richdem as rd

filled = rd.fill_depressions(dem, nodata=-9999, epsilon=True)
props  = rd.flow_proportions_d8(filled, nodata=-9999)
accum  = rd.flow_accumulation(props)
slope  = rd.terrain_attribute(dem, "slope_degrees", cell_size=30, nodata=-9999)
```

There are optional extras:

* `richdem[cli]` provides command-line tools which operate on raster files
* `richdem[plot]` is needed for `richdem.show()`

See the [repository](https://github.com/r-barnes/richdem) for documentation and for how
to cite RichDEM and the algorithms it uses.
