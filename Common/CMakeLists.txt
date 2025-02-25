#------------------------------------------------------------
# CMakeLists for Common Lib
#------------------------------------------------------------

message(STATUS "Configuring common lib ")

## SOURCES
file(GLOB COMMON_SRC *.cpp)

## Stokes Problem
add_library(hlCommonLib STATIC ${COMMON_SRC})

target_link_libraries(hlCommonLib ${Trilinos_LIBRARIES})
target_link_libraries(hlCommonLib ${hiperlife_LIBRARIES})
