# Finds PnetCDF (https://parallel-netcdf.github.io) and defines PnetCDF::PnetCDF.
# Looks in PnetCDF_ROOT, $PNETCDF_DIR (set by Perlmutter's cray-parallel-netcdf
# module) and the system paths (Debian and Ubuntu: libpnetcdf-dev).
find_path(PnetCDF_INCLUDE_DIR pnetcdf.h HINTS ENV PNETCDF_DIR PATH_SUFFIXES include)
find_library(PnetCDF_LIBRARY pnetcdf HINTS ENV PNETCDF_DIR PATH_SUFFIXES lib)
include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(PnetCDF REQUIRED_VARS PnetCDF_LIBRARY PnetCDF_INCLUDE_DIR)
mark_as_advanced(PnetCDF_INCLUDE_DIR PnetCDF_LIBRARY)
if (PnetCDF_FOUND AND NOT TARGET PnetCDF::PnetCDF)
  add_library(PnetCDF::PnetCDF UNKNOWN IMPORTED)
  set_target_properties(PnetCDF::PnetCDF PROPERTIES IMPORTED_LOCATION "${PnetCDF_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${PnetCDF_INCLUDE_DIR}")
endif()
