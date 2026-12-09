cmake_minimum_required(VERSION 3.16)

project(P3DSR
    VERSION 0.1.0
    DESCRIPTION "P3DSR - a small C99 rigid body physics engine"
    LANGUAGES C
)

#   cmake -S . -B build
#   cmake --build build --config Release
#   ctest --test-dir build -C Release --output-on-failure
#   build/Release/p3dsr_demo.exe          (Windows: the R3DSR-rendered test scene)
#
# The demo is drawn with R3DSR, which CMake downloads the first time it configures (the commit below, checked
# against its hash). To build it from a copy you already have instead:
#   -DFETCHCONTENT_SOURCE_DIR_R3DSR=path/to/r3dsr

option(P3DSR_BUILD_TESTS "Build the test program and register it with CTest" ${PROJECT_IS_TOP_LEVEL})
option(P3DSR_BUILD_DEMO "Build p3dsr_demo, a Win32 scene drawn with the R3DSR software renderer"
       ${PROJECT_IS_TOP_LEVEL})
set(P3DSR_R3DSR_COMMIT 534a5d24ab6cb0fd4f65b1e7ad4fbfa4771759a9)
set(P3DSR_R3DSR_SHA256 5d674312968799f24b9d60aaa89097910bfcfce7f5ceba525618d4ce87798cf9)

function(p3dsr_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
        target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra)
    endif()
endfunction()

add_library(p3dsr STATIC p3dsr.h p3dsr_math.h p3dsr_internal.h
    p3dsr_world.c p3dsr_collide.c p3dsr_mesh.c p3dsr_joint.c p3dsr_vehicle.c)
add_library(p3dsr::p3dsr ALIAS p3dsr)
target_include_directories(p3dsr PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(p3dsr PUBLIC c_std_99)
if(NOT MSVC)
    target_link_libraries(p3dsr PUBLIC m)
endif()
p3dsr_warnings(p3dsr)

if(P3DSR_BUILD_TESTS)
    enable_testing()
    add_executable(p3dsr_tests tests/test_p3dsr.c)
    target_link_libraries(p3dsr_tests PRIVATE p3dsr)
    p3dsr_warnings(p3dsr_tests)
    add_test(NAME p3dsr_tests COMMAND p3dsr_tests)
endif()

if(P3DSR_BUILD_DEMO AND WIN32)
    include(FetchContent)
    if(POLICY CMP0135)
        cmake_policy(SET CMP0135 NEW) # extracted files get the time they were extracted
    endif()
    FetchContent_Declare(r3dsr
        URL https://github.com/Papaiart/r3dsr/archive/${P3DSR_R3DSR_COMMIT}.zip
        URL_HASH SHA256=${P3DSR_R3DSR_SHA256}
    )
    FetchContent_MakeAvailable(r3dsr) # as a subproject R3DSR builds only its libraries
    add_executable(p3dsr_demo WIN32 demo/main.c)
    target_link_libraries(p3dsr_demo PRIVATE p3dsr r3dsr::r3dsr user32 gdi32 dwmapi)
    target_include_directories(p3dsr_demo PRIVATE ${r3dsr_SOURCE_DIR}/support) # r3dsr_bmp.h for --capture
    p3dsr_warnings(p3dsr_demo)
endif()
