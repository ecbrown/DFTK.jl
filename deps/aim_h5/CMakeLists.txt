cmake_minimum_required(VERSION 3.16)
project(dftk_aimh5 LANGUAGES C)

set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

set(FETCHCONTENT_FULLY_DISCONNECTED ON CACHE BOOL "Disallow third-party downloads" FORCE)

find_package(Threads REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C)

add_library(dftk_aimh5 SHARED dftk_aimh5.c)
set_target_properties(dftk_aimh5 PROPERTIES
  C_STANDARD 17
  C_STANDARD_REQUIRED ON
  C_EXTENSIONS OFF
  OUTPUT_NAME "dftk_aimh5"
)

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|IntelLLVM")
  target_compile_options(dftk_aimh5 PRIVATE -Wall -Wextra -Werror -Werror=vla)
endif()

if(HDF5_INCLUDE_DIRS)
  target_include_directories(dftk_aimh5 SYSTEM PRIVATE ${HDF5_INCLUDE_DIRS})
endif()

if(TARGET HDF5::HDF5)
  target_link_libraries(dftk_aimh5 PRIVATE HDF5::HDF5 Threads::Threads m)
else()
  target_link_libraries(dftk_aimh5 PRIVATE ${HDF5_C_LIBRARIES} ${HDF5_LIBRARIES} Threads::Threads m)
endif()
