# Hadronization of genDIS's struck system with Pythia 8 (tools/run_eic_sim.sh --hadronize). Build inside eic-shell:
#   cmake -S tools/hadronize -B tools/hadronize/build && cmake --build tools/hadronize/build
cmake_minimum_required(VERSION 3.16)
project(hadronize CXX)
set(CMAKE_CXX_STANDARD 17)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(HepMC3 REQUIRED)
find_path(PYTHIA8_INCLUDE_DIR Pythia8/Pythia.h REQUIRED)
find_library(PYTHIA8_LIBRARY pythia8 REQUIRED)
add_executable(hadronize hadronize.cc)
target_include_directories(hadronize PRIVATE ${HEPMC3_INCLUDE_DIR} ${PYTHIA8_INCLUDE_DIR})
target_link_libraries(hadronize PRIVATE ${PYTHIA8_LIBRARY} ${HEPMC3_LIBRARIES} ${CMAKE_DL_LIBS})
