"""stone — STation Observations to NetCDF Export.

Reads daily station files (text, one file per variable and day) and writes one netCDF file
(time × location) per configured output, with station positions and geoinfo from a gridded
file, in the layout read by WeatherGenerator's station reader (DataReaderSynop).
"""

__version__ = "0.2.1"
