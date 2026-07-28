#============================================================
#======================== Initialize ========================
#============================================================
cmake_minimum_required(VERSION 3.10.0)

project(MechanicalFractureModel VERSION 5.0)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX "${HL_BASE_PATH}" CACHE PATH "Install directory" FORCE)
endif(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)

message(STATUS "Configuring ${CMAKE_PROJECT_NAME} project.")

if(CMAKE_BUILD_TYPE STREQUAL "")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
  message(STATUS "Hiperlife build type not set, default build type: ${CMAKE_BUILD_TYPE}")
else()
  message(STATUS "Hiperlife build type set to: ${CMAKE_BUILD_TYPE}")
endif()

#============================================================
#============ HIPERLIFE AND DEPENDENCIES ====================
#============================================================
find_package(hiperlife REQUIRED HINTS ${HL_BASE_PATH})

if(hiperlife_FOUND)
  message(STATUS "  hiperlife:\t Found version ${hiperlife_VERSION} at ${hiperlife_DIR}")
  message(STATUS "  hiperlife include dirs: ${hiperlife_INCLUDE_DIR}")
  message(STATUS "  hiperlife libs: ${hiperlife_LIBRARIES}")
endif(hiperlife_FOUND)

if(hiperlife_VERSION VERSION_GREATER ${PROJECT_NAME}_VERSION)
  message(FATAL_ERROR "The version of hiperlife (${hiperlife_VERSION}) is greater than this project version (${hl_BaseProject_VERSION}). Please update")
elseif(NOT hiperlife_VERSION VERSION_EQUAL ${PROJECT_NAME}_VERSION)
  message(WARNING "hiperlife version (${hiperlife_VERSION}) and this project version (${${PROJECT_NAME}_VERSION}) do not match. This may cause issues. Please consider updating")
endif()

#============================================================
#==================== PROJECT SETTINGS ======================
#============================================================
#Includes
include_directories(${hiperlife_INCLUDE_DIR})

set(CMAKE_SKIP_BUILD_RPATH FALSE)
set(CMAKE_BUILD_WITH_INSTALL_RPATH TRUE)
set(CMAKE_INSTALL_RPATH ";${CMAKE_INSTALL_PREFIX}/lib;${hiperlife_LIBRARIES}")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

add_subdirectory(Common)

include_directories(${CMAKE_CURRENT_LIST_DIR}/Common)
add_subdirectory(MechanicalFractureModel)
add_subdirectory(StrainAnalysis)
add_subdirectory(HyperelasticRingInstabilities)

