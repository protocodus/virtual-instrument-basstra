cmake_minimum_required(VERSION 3.22)

# Basstra: a physically modelled electric bass, Electry's sibling. The
# JUCE-free engine and performer and their tools; there is no plug-in or
# editor yet (Rack-first, standard P4).
project(Basstra VERSION 3.12.5 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(BASSTRA_BUILD_TOOLS "Build the renderers and the level tool" ON)
option(BASSTRA_ENABLE_SANITIZERS "Instrument the DSP, tests and tools with ASan and UBSan" OFF)
option(BASSTRA_BUILD_FUZZER "Build BasstraDspFuzz as a Clang libFuzzer target" OFF)
option(BASSTRA_REQUIRE_PYTHON_TESTS
    "Fail to configure unless Python 3 is found for the Python checks (CI sets it)" OFF)

if(BASSTRA_ENABLE_SANITIZERS OR BASSTRA_BUILD_FUZZER)
    if(MSVC OR NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        message(FATAL_ERROR "Sanitizer builds need Clang or GCC")
    endif()
    add_compile_options(-fsanitize=address,undefined,float-cast-overflow
        -fno-sanitize-recover=all -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined,float-cast-overflow)
endif()

include(CTest)
find_package(Threads REQUIRED)

add_subdirectory(External/ProtocodusDSP EXCLUDE_FROM_ALL)

set(BASSTRA_DSP_SOURCES
    Source/DSP/BassAmp.cpp
    Source/DSP/BassBridge.cpp
    Source/DSP/BassCircuit.cpp
    Source/DSP/BassString.cpp
    Source/DSP/BasstraEngine.cpp
    Source/DSP/BasstraPerformer.cpp)

add_library(BasstraDSP STATIC
    ${BASSTRA_DSP_SOURCES}
    Source/DSP/BassAmp.h
    Source/DSP/BassBridge.h
    Source/DSP/BassCircuit.h
    Source/DSP/BassString.h
    Source/DSP/BasstraEngine.h
    Source/DSP/BasstraPerformer.h
    Source/DSP/OutputStage.h)
target_include_directories(BasstraDSP PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/Source")
target_link_libraries(BasstraDSP PUBLIC Protocodus::DSP)
target_compile_features(BasstraDSP PUBLIC cxx_std_17)
set_target_properties(BasstraDSP PROPERTIES CXX_STANDARD 17 POSITION_INDEPENDENT_CODE ON)
if(MSVC)
    target_compile_options(BasstraDSP PRIVATE /W4 /permissive-)
else()
    target_compile_options(BasstraDSP PRIVATE -Wall -Wextra -Wpedantic)
endif()

# The Rack Extension compiles these sources with the Jukebox SDK's C++17
# toolchain and the flags in its build45.py (Electry's, which this engine
# comes from); this target proves that build here before a pin advances.
if(NOT MSVC)
    add_library(BasstraDSPCxx17 OBJECT ${BASSTRA_DSP_SOURCES})
    target_include_directories(BasstraDSPCxx17 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/Source")
    target_link_libraries(BasstraDSPCxx17 PRIVATE Protocodus::DSP)
    set_target_properties(BasstraDSPCxx17 PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    target_compile_definitions(BasstraDSPCxx17 PRIVATE BASSTRA_EMBEDDED_TARGET=1)
    target_compile_options(BasstraDSPCxx17 PRIVATE
        -Wall -Wextra -Werror -fno-exceptions -fno-rtti -fno-builtin)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        target_compile_options(BasstraDSPCxx17 PRIVATE
            -fnew-alignment=8 -fno-aligned-allocation -Wover-aligned)
    endif()
endif()

if(BASSTRA_BUILD_TOOLS)
    add_executable(RenderBasstra Tools/RenderBasstra.cpp)
    target_link_libraries(RenderBasstra PRIVATE BasstraDSP)

    add_executable(BasstraLevels Tools/BasstraLevels.cpp)
    target_link_libraries(BasstraLevels PRIVATE BasstraDSP)
endif()

if(BUILD_TESTING)
    foreach(suite IN ITEMS BassBridge BassCircuit BassString BasstraEngine BasstraPerformer BassAmp)
        string(REGEX REPLACE "^Basstra" "" short "${suite}")
        add_executable(Basstra${short}Tests Tests/${suite}Tests.cpp)
        target_link_libraries(Basstra${short}Tests PRIVATE BasstraDSP)
        add_test(NAME Basstra.${short} COMMAND Basstra${short}Tests)
    endforeach()

    add_executable(BasstraPlayingAudioTests Tests/PlayingAudioTests.cpp)
    target_link_libraries(BasstraPlayingAudioTests PRIVATE BasstraDSP)
    add_test(NAME Basstra.PlayingAudio COMMAND BasstraPlayingAudioTests)
    set_tests_properties(Basstra.PlayingAudio PROPERTIES LABELS audio)

    add_executable(BasstraParameterMatrixTests Tests/ParameterMatrixTests.cpp)
    target_link_libraries(BasstraParameterMatrixTests PRIVATE BasstraDSP Threads::Threads)
    add_test(NAME Basstra.ParameterReach
             COMMAND BasstraParameterMatrixTests --reach --jobs 4)
    set_tests_properties(Basstra.ParameterReach PROPERTIES TIMEOUT 1800)
    add_test(NAME Basstra.ParameterMatrix
             COMMAND BasstraParameterMatrixTests --jobs 4)
    set_tests_properties(Basstra.ParameterMatrix PROPERTIES LABELS fuzz TIMEOUT 1800)

    if((CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_CONFIGURATION_TYPES)
       AND NOT BASSTRA_ENABLE_SANITIZERS AND NOT BASSTRA_BUILD_FUZZER)
        add_executable(BasstraCpuBudgetTests Tests/CpuBudgetTests.cpp)
        target_link_libraries(BasstraCpuBudgetTests PRIVATE BasstraDSP)
        add_test(NAME Basstra.CpuBudget COMMAND BasstraCpuBudgetTests)
        set_tests_properties(Basstra.CpuBudget PROPERTIES LABELS perf RUN_SERIAL TRUE TIMEOUT 900)
    endif()

    add_executable(BasstraDspFuzzReplay Tests/DspFuzz.cpp)
    target_link_libraries(BasstraDspFuzzReplay PRIVATE BasstraDSP)
    target_compile_definitions(BasstraDspFuzzReplay PRIVATE PROTOCODUS_FUZZ_MAIN=1)
    file(GLOB BASSTRA_FUZZ_REPRODUCERS CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/Tests/Fixtures/fuzz/*")
    add_test(NAME Basstra.DspFuzzReplay
             COMMAND BasstraDspFuzzReplay -seed=1 -runs=300 -max_len=1024 ${BASSTRA_FUZZ_REPRODUCERS})
    set_tests_properties(Basstra.DspFuzzReplay PROPERTIES TIMEOUT 600)

    if(BASSTRA_BUILD_FUZZER)
        if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            message(FATAL_ERROR "BASSTRA_BUILD_FUZZER requires Clang")
        endif()
        add_executable(BasstraDspFuzz Tests/DspFuzz.cpp ${BASSTRA_DSP_SOURCES})
        target_include_directories(BasstraDspFuzz PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/Source")
        target_link_libraries(BasstraDspFuzz PRIVATE Protocodus::DSP)
        target_compile_options(BasstraDspFuzz PRIVATE -fsanitize=fuzzer-no-link)
        target_link_options(BasstraDspFuzz PRIVATE -fsanitize=fuzzer)
        file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fuzz-corpus"
                            "${CMAKE_CURRENT_BINARY_DIR}/fuzz-artifacts")
        add_test(NAME Basstra.DspFuzz
                 COMMAND BasstraDspFuzz -seed=1 -max_total_time=120 -max_len=4096
                         -timeout=30 -rss_limit_mb=2048
                         "-artifact_prefix=${CMAKE_CURRENT_BINARY_DIR}/fuzz-artifacts/"
                         "${CMAKE_CURRENT_BINARY_DIR}/fuzz-corpus"
                         ${BASSTRA_FUZZ_REPRODUCERS})
        set_tests_properties(Basstra.DspFuzz PROPERTIES LABELS fuzz TIMEOUT 600)
    endif()

    # Every test carries exactly one tier label so CI selects tiers with
    # `ctest -L`; tests not labelled above are unit contracts.
    get_property(BASSTRA_TESTS DIRECTORY PROPERTY TESTS)
    foreach(test IN LISTS BASSTRA_TESTS)
        get_test_property(${test} LABELS test_labels)
        if(NOT test_labels)
            set_tests_properties(${test} PROPERTIES LABELS unit)
        endif()
    endforeach()
endif()
