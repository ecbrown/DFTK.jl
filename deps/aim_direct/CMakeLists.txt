cmake_minimum_required(VERSION 3.16)
project(dftk_aim_direct LANGUAGES C)

set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

option(AIM_DIRECT "Build optional direct libaim 0.0.1 C17 bridge" OFF)
set(FETCHCONTENT_FULLY_DISCONNECTED ON CACHE BOOL "Disallow third-party downloads" FORCE)

if(NOT AIM_DIRECT)
  message(STATUS "AIM_DIRECT=OFF: skipping libaim 0.0.1 direct C17 bridge build")
  return()
endif()

find_package(Threads REQUIRED)
find_package(HDF5 QUIET COMPONENTS C)

add_library(dftk_aim_direct SHARED
  amalgamation/aim.c
  dftk_aim_bridge.c
)

set_target_properties(dftk_aim_direct PROPERTIES
  C_STANDARD 17
  C_STANDARD_REQUIRED ON
  C_EXTENSIONS OFF
  OUTPUT_NAME "dftk_aim_direct"
)

target_include_directories(dftk_aim_direct PUBLIC
  "${CMAKE_CURRENT_SOURCE_DIR}"
  "${CMAKE_CURRENT_SOURCE_DIR}/amalgamation"
)

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
  set_source_files_properties(dftk_aim_bridge.c PROPERTIES
    COMPILE_OPTIONS "-Wall;-Wextra;-Werror;-Werror=vla"
  )
  set_source_files_properties(amalgamation/aim.c PROPERTIES
    COMPILE_OPTIONS "-Werror=vla"
  )
endif()

set(DFTK_AIM_LINK_LIBS Threads::Threads)
if(UNIX AND NOT APPLE)
  list(APPEND DFTK_AIM_LINK_LIBS m ${CMAKE_DL_LIBS})
endif()

if(HDF5_FOUND)
  target_compile_definitions(dftk_aim_direct PRIVATE AIM_HAVE_HDF5=1)
  if(HDF5_INCLUDE_DIRS)
    target_include_directories(dftk_aim_direct SYSTEM PRIVATE ${HDF5_INCLUDE_DIRS})
  endif()
  if(TARGET HDF5::HDF5)
    list(APPEND DFTK_AIM_LINK_LIBS HDF5::HDF5)
  else()
    list(APPEND DFTK_AIM_LINK_LIBS ${HDF5_C_LIBRARIES} ${HDF5_LIBRARIES})
  endif()
endif()

target_link_libraries(dftk_aim_direct PRIVATE ${DFTK_AIM_LINK_LIBS})
