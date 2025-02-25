#------------------------------------------------------------
# CMakeLists for SlenderModelCylCoords
#------------------------------------------------------------

get_filename_component(CURRENT_APP ${CMAKE_CURRENT_LIST_DIR} NAME)
message(STATUS "Configuring ${CURRENT_APP} ")

## SOURCES
file(GLOB SRC_FILES *.cpp)

## Stokes Problem
set(exProblem "hl${CURRENT_APP}")
add_executable(${exProblem} ${SRC_FILES} ${COMMON_SRC})

target_link_libraries(${exProblem} hlCommonLib)
target_link_libraries(${exProblem} ${hiperlife_LIBRARIES})

install(TARGETS ${exProblem} DESTINATION ${CMAKE_INSTALL_PREFIX}/cECMFractureModel)

