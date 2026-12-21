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
# The demo is drawn with R3DSR and its panels with UI3DSR, which CMake downloads the first time it configures (the
# commits below, checked against their hashes). To build it from copies you already have instead:
#   -DFETCHCONTENT_SOURCE_DIR_R3DSR=path/to/r3dsr -DFETCHCONTENT_SOURCE_DIR_UI3DSR=path/to/ui3dsr

if(CMAKE_VERSION VERSION_LESS 3.21) # PROJECT_IS_TOP_LEVEL came with 3.21
    string(COMPARE EQUAL "${CMAKE_SOURCE_DIR}" "${PROJECT_SOURCE_DIR}" PROJECT_IS_TOP_LEVEL)
endif()
option(P3DSR_BUILD_TESTS "Build the test program and register it with CTest" ${PROJECT_IS_TOP_LEVEL})
option(P3DSR_BUILD_DEMO "Build p3dsr_demo, a Win32 scene drawn with the R3DSR software renderer"
       ${PROJECT_IS_TOP_LEVEL})
set(P3DSR_R3DSR_COMMIT fb383421f34276f82047bfb6e944031de4cd2595)
set(P3DSR_R3DSR_SHA256 cf366954aaa71d718d852d77e52fd202c91d236613c65426529443649a3ee5ab)
set(P3DSR_UI3DSR_COMMIT 538451b385628ba6cbc10820747cade2118df232)
set(P3DSR_UI3DSR_SHA256 21a17826872a2c1f81d73175331ee85b7729bcac14fa03cdfe29e200e0103889)

# Warnings, and no contracted multiply-adds: a fused a * b + c is rounded once where the source rounds it twice, and
# a scene must step to the same bits on every platform. MSVC's default /fp:precise does not contract.
function(p3dsr_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
        target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -ffp-contract=off)
    endif()
endfunction()

add_library(p3dsr STATIC p3dsr.h p3dsr_math.h p3dsr_internal.h
    p3dsr_world.c p3dsr_collide.c p3dsr_mesh.c p3dsr_joint.c p3dsr_vehicle.c p3dsr_cloth.c)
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
    FetchContent_Declare(ui3dsr
        URL https://github.com/Papaiart/ui3dsr/archive/${P3DSR_UI3DSR_COMMIT}.zip
        URL_HASH SHA256=${P3DSR_UI3DSR_SHA256}
    )
    FetchContent_MakeAvailable(r3dsr ui3dsr) # as subprojects both build only their libraries; UI3DSR after R3DSR
    add_executable(p3dsr_demo WIN32 demo/main.c)
    target_link_libraries(p3dsr_demo PRIVATE p3dsr r3dsr::r3dsr ui3dsr::r3dsr user32 gdi32 dwmapi)
    target_include_directories(p3dsr_demo PRIVATE ${r3dsr_SOURCE_DIR}/support) # r3dsr_bmp.h for --capture
    p3dsr_warnings(p3dsr_demo)
endif()
