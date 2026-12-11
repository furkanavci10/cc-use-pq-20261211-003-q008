cmake_minimum_required(VERSION 3.16)
project(drainage_rehearsal LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
option(DRAIN_ASAN "Enable AddressSanitizer" OFF)
if(DRAIN_ASAN)
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address -no-pie)
endif()
add_compile_options(-Wall -Wextra -Wpedantic)
add_library(drain
  src/scenario/reader.cpp src/scenario/network.cpp
  src/transport/flux.cpp src/transport/advance.cpp
  src/assessment/account.cpp src/assessment/observations.cpp
  src/assessment/report.cpp src/scenario/rehearsal.cpp
  src/scenario/hydraulics.cpp src/assessment/comparison.cpp
  src/assessment/receipts.cpp)
target_include_directories(drain PUBLIC include)
add_executable(drainage app/main.cpp)
target_link_libraries(drainage PRIVATE drain)
enable_testing()
foreach(suite scenario numerics rehearsal receipts)
  add_executable(test_${suite} tests/${suite}.cpp)
  target_link_libraries(test_${suite} PRIVATE drain)
  add_test(NAME ${suite} COMMAND test_${suite})
endforeach()
add_test(NAME cli COMMAND drainage "${CMAKE_CURRENT_SOURCE_DIR}/examples/commission.drain")
add_test(NAME cli_receipts COMMAND drainage "${CMAKE_CURRENT_SOURCE_DIR}/examples/trace.drain")
set_tests_properties(cli_receipts PROPERTIES PASS_REGULAR_EXPRESSION "drainage-receipts,1")
