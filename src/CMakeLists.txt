# cm1k library. Sources are globbed per directory, so adding a file never
# requires editing a shared CMakeLists.txt.
file(GLOB_RECURSE CM1K_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/cm1k/*.cpp)

add_library(cm1k ${CM1K_SOURCES})
target_include_directories(cm1k PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/cm1k)
target_link_libraries(cm1k PUBLIC ekat::KokkosUtils ekat::Pack ekat::Algorithm)
if (CM1K_DOUBLE_PRECISION)
  target_compile_definitions(cm1k PUBLIC CM1K_DOUBLE_PRECISION)
endif()
