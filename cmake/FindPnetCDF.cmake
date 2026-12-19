# PnetCDF (C interface): target PnetCDF::PnetCDF. Looks in PNETCDF_DIR (set by
# the cray-parallel-netcdf module) and the usual system paths.
find_path(PnetCDF_INCLUDE_DIR pnetcdf.h HINTS ${PNETCDF_DIR} ENV PNETCDF_DIR PATH_SUFFIXES include)
find_library(PnetCDF_LIBRARY pnetcdf HINTS ${PNETCDF_DIR} ENV PNETCDF_DIR PATH_SUFFIXES lib lib64)
include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(PnetCDF REQUIRED_VARS PnetCDF_LIBRARY PnetCDF_INCLUDE_DIR)
if (PnetCDF_FOUND AND NOT TARGET PnetCDF::PnetCDF)
  add_library(PnetCDF::PnetCDF UNKNOWN IMPORTED)
  set_target_properties(PnetCDF::PnetCDF PROPERTIES IMPORTED_LOCATION "${PnetCDF_LIBRARY}"
                        INTERFACE_INCLUDE_DIRECTORIES "${PnetCDF_INCLUDE_DIR}")
endif()
mark_as_advanced(PnetCDF_INCLUDE_DIR PnetCDF_LIBRARY)
