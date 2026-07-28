#------------------------------------------------------------
# CMakeLists for HyperelasticRingInstabilities
#------------------------------------------------------------

get_filename_component(CURRENT_APP ${CMAKE_CURRENT_LIST_DIR} NAME)
message(STATUS "Configuring ${CURRENT_APP} ")

## SOURCES
set(exProblem "hl${CURRENT_APP}")

add_executable("${exProblem}Compression" ProblemRingCompression.cpp Physics.cpp Utils.cpp)
target_link_libraries(${exProblem}Compression hlCommonLib)
target_link_libraries(${exProblem}Compression ${hiperlife_LIBRARIES})
install(TARGETS ${exProblem}Compression DESTINATION ${CMAKE_INSTALL_PREFIX})

add_executable("${exProblem}Necking" ProblemRingNecking.cpp Physics.cpp Utils.cpp)
target_link_libraries(${exProblem}Necking hlCommonLib)
target_link_libraries(${exProblem}Necking ${hiperlife_LIBRARIES})
install(TARGETS ${exProblem}Necking DESTINATION ${CMAKE_INSTALL_PREFIX})

add_executable("${exProblem}Fracture" ProblemRingFracture.cpp Physics.cpp Utils.cpp)
target_link_libraries(${exProblem}Fracture hlCommonLib)
target_link_libraries(${exProblem}Fracture ${hiperlife_LIBRARIES})
install(TARGETS ${exProblem}Fracture DESTINATION ${CMAKE_INSTALL_PREFIX})

