cmake_minimum_required(VERSION 3.30)
if(NOT DEFINED CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET
        "10.15"
        CACHE STRING "Minimum supported macOS version")
endif()
set(OPENSCOFO_MACOS_DEPLOYMENT_TARGET "${CMAKE_OSX_DEPLOYMENT_TARGET}")

project(
    OpenScofo
    VERSION 0.4.0
    LANGUAGES C CXX
    HOMEPAGE_URL "https://charlesneimog.github.io/OpenScofo/"
    DESCRIPTION "OpenScofo is a Open Source Score Follower designed for contemporary music")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(BUILD_SHARED_LIBS OFF)

if(LINUX)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fdiagnostics-color=always")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fdiagnostics-color=always")
endif()

set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
set(SPDLOG_BUILD_SHARED OFF)
set(BUILD_EXAMPLES OFF)

# ╭──────────────────────────────────────╮
# │          Libraries Versions          │
# ╰──────────────────────────────────────╯
set(TREE_SITTER_VERSION "v0.27.2")
set(PFFFT_VERSION "v1.1.0")
set(AUDIOFILE_VERSION "1.1.4")
set(SPDLOG_VERSION "v1.17.0")
set(MIPP_VERSION "")
set(LUA_VERSION "v5.5.0")
set(PDCMAKE_VERSION "v2.0.19")

# ╭──────────────────────────────────────╮
# │               Options                │
# ╰──────────────────────────────────────╯
option(OPENSCOFO_BUILD_PD_OBJECT "Build PureData Object" OFF)
option(OPENSCOFO_BUILD_PY_MODULE "Build Python Module" OFF)
option(OPENSCOFO_BUILD_MAX_OBJECT "Build Max Object" OFF)
option(OPENSCOFO_BUILD_CSOUND_PLUGIN "Build CSound Plugin" OFF)
option(OPENSCOFO_BUILD_SC_PLUGIN "Build SuperCollider Plugin" OFF)
option(OPENSCOFO_BUILD_VAMP_PLUGIN "Build Vamp Plugin" OFF)
option(OPENSCOFO_BUILD_TESTS "Build Tests" ON)
option(OPENSCOFO_RUN_TESTS_ON_BUILD "Run tests as part of every build" ON)
option(OPENSCOFO_BUILD_BENCHMARKS "Build performance benchmarks" OFF)
option(OPENSCOFO_BUILD_ALL "Build All OpenScofo Tests and Wrappers" ON)
option(OPENSCOFO_BUILD_WITH_LUA "Build Lua Module embbeded on OpenScofo" ON)
option(OPENSCOFO_UPDATE_LANGUAGE "Update OpenScofo language grammar.js" ON)
option(OPENSCOFO_ENABLE_NATIVE_OPTIMIZATIONS "Build with native CPU optimizations" ON)
option(OPENSCOFO_ENABLE_IPO "Enable interprocedural optimization (LTO) when supported" ON)
option(OPENSCOFO_USE_YIN "Choose between Yin and Sigmund (sigmund~ pd object)" OFF)
option(OPENSCOFO_TRAINING "Build the native OpenScofo training API and host externals" OFF)

add_definitions(-DOPENSCOFO_VERSION="${PROJECT_VERSION}")

# ╭──────────────────────────────────────╮
# │                Tests                 │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_TESTS)
    # Must be enabled here so ctest --test-dir build discovers subdirectory tests.
    enable_testing()
endif()

if(EMSCRIPTEN)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -pthread -matomics -mbulk-memory -msimd128 -sUSE_BOOST_HEADERS=1")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -O3 -pthread -matomics -mbulk-memory -msimd128")
elseif(WIN32)
    add_compile_definitions(_WIN32_WINNT=0x0601)
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()

if(OPENSCOFO_BUILD_ALL)
    set(OPENSCOFO_BUILD_PY_MODULE ON)
    set(OPENSCOFO_BUILD_PD_OBJECT ON)
    set(OPENSCOFO_BUILD_MAX_OBJECT ON)
    set(OPENSCOFO_BUILD_VAMP_PLUGIN ON)
    set(OPENSCOFO_BUILD_SC_PLUGIN ON)
    set(OPENSCOFO_TRAINING ON)
    if(NOT WIN32)
        set(OPENSCOFO_BUILD_CSOUND_PLUGIN ON)
    endif()
endif()

# ╭──────────────────────────────────────╮
# │               PD CMAKE               │
# ╰──────────────────────────────────────╯
include(FetchContent)

set(PDCMAKE_FILE "${CMAKE_BINARY_DIR}/pd.cmake")

if(NOT EXISTS "${PDCMAKE_FILE}")
    file(
        DOWNLOAD "https://raw.githubusercontent.com/pure-data/pd.cmake/refs/tags/${PDCMAKE_VERSION}/pd.cmake"
        "${PDCMAKE_FILE}"
        STATUS PDCMAKE_DOWNLOAD_STATUS
        SHOW_PROGRESS)
    list(GET PDCMAKE_DOWNLOAD_STATUS 0 PDCMAKE_DOWNLOAD_CODE)
    list(GET PDCMAKE_DOWNLOAD_STATUS 1 PDCMAKE_DOWNLOAD_MESSAGE)
    if(NOT PDCMAKE_DOWNLOAD_CODE EQUAL 0)
        message(FATAL_ERROR "Failed to download pd.cmake: ${PDCMAKE_DOWNLOAD_MESSAGE}")
    endif()
endif()

set(PD_LIB_DIR "${CMAKE_INSTALL_PREFIX}")
include("${PDCMAKE_FILE}")
# ╭──────────────────────────────────────╮
# │             CPM Package              │
# ╰──────────────────────────────────────╯
set(CPM_FILE ${CMAKE_BINARY_DIR}/CPM.cmake)
set(CPM_VERSION "0.42.1")
if(NOT EXISTS "${CPM_FILE}")
    file(DOWNLOAD "https://github.com/cpm-cmake/CPM.cmake/releases/download/v${CPM_VERSION}/CPM.cmake" ${CPM_FILE})
endif()
include(${CPM_FILE})

# ╭──────────────────────────────────────╮
# │             Tree-Sitter              │
# ╰──────────────────────────────────────╯
FetchContent_Declare(
    tree-sitter
    GIT_REPOSITORY https://github.com/tree-sitter/tree-sitter.git
    GIT_TAG ${TREE_SITTER_VERSION}
    EXCLUDE_FROM_ALL)
FetchContent_MakeAvailable(tree-sitter)

set(GRAMMAR_BUILD_DIR "${CMAKE_BINARY_DIR}/openscofo_grammar")
set(GRAMMAR_JS_SRC "${CMAKE_CURRENT_SOURCE_DIR}/Sources/Language/grammar.js")
set(GRAMMAR_JS_BUILD "${GRAMMAR_BUILD_DIR}/grammar.js")

set(GRAMMAR_JSON_SRC "${CMAKE_CURRENT_SOURCE_DIR}/Sources/Language/tree-sitter.json")
set(GRAMMAR_JSON_BUILD "${GRAMMAR_BUILD_DIR}/tree-sitter.json")

set(PARSER_GENERATED_OUTPUT "${GRAMMAR_BUILD_DIR}/src/parser.c")
set(PARSER_COMMITTED_OUTPUT "${CMAKE_CURRENT_SOURCE_DIR}/Sources/Language/src/parser.c")
set(PARSER_BYPRODUCTS "${GRAMMAR_BUILD_DIR}/src/node-types.json")

set(OPENSCOFO_ONLINE_EDITOR_WASM
    "${CMAKE_CURRENT_SOURCE_DIR}/Resources/Score-Editor/tree-sitter/tree-sitter-openscofo.wasm")

if(OPENSCOFO_UPDATE_LANGUAGE)
    find_program(
        TREE_SITTER_EXECUTABLE
        NAMES tree-sitter
        DOC "tree-sitter CLI executable")
    if(NOT TREE_SITTER_EXECUTABLE)
        message(
            WARNING "tree-sitter CLI not found; using the committed OpenScofo parser without updating the language. "
                    "Install tree-sitter-cli to regenerate it.")
        set(OPENSCOFO_UPDATE_LANGUAGE OFF)
    endif()
endif()

if(OPENSCOFO_UPDATE_LANGUAGE)
    add_custom_command(
        OUTPUT "${PARSER_GENERATED_OUTPUT}"
        BYPRODUCTS "${PARSER_BYPRODUCTS}" "${GRAMMAR_BUILD_DIR}/src/grammar.json"
        COMMAND ${CMAKE_COMMAND} -E make_directory "${GRAMMAR_BUILD_DIR}"
        COMMAND ${CMAKE_COMMAND} -E make_directory "${GRAMMAR_BUILD_DIR}/src"
        COMMAND ${CMAKE_COMMAND} -E copy "${GRAMMAR_JS_SRC}" "${GRAMMAR_JS_BUILD}"
        COMMAND ${CMAKE_COMMAND} -E copy "${GRAMMAR_JSON_SRC}" "${GRAMMAR_JSON_BUILD}"
        COMMAND ${CMAKE_COMMAND} -E chdir "${GRAMMAR_BUILD_DIR}" ${TREE_SITTER_EXECUTABLE} generate
        WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
        DEPENDS "${GRAMMAR_JS_SRC}" "${GRAMMAR_JSON_SRC}"
        COMMENT "Generating Tree-sitter parser..."
        VERBATIM)

    add_custom_target(generate_tree_sitter_parser DEPENDS "${PARSER_GENERATED_OUTPUT}")
    set(PARSER_OUTPUT "${PARSER_GENERATED_OUTPUT}")
else()
    set(PARSER_OUTPUT "${PARSER_COMMITTED_OUTPUT}")
endif()

# Biblioteca
add_library(score_parser STATIC "${PARSER_OUTPUT}")
set_target_properties(score_parser PROPERTIES POSITION_INDEPENDENT_CODE ON)

if(OPENSCOFO_UPDATE_LANGUAGE)
    add_dependencies(score_parser generate_tree_sitter_parser)
endif()

# Keep the native and online-editor parsers in sync whenever the language is updated.
if(OPENSCOFO_UPDATE_LANGUAGE)
    add_custom_command(
        OUTPUT "${OPENSCOFO_ONLINE_EDITOR_WASM}"
        COMMAND ${CMAKE_COMMAND} -E chdir "${GRAMMAR_BUILD_DIR}" ${TREE_SITTER_EXECUTABLE} build --wasm
        COMMAND ${CMAKE_COMMAND} -E copy "${GRAMMAR_BUILD_DIR}/tree-sitter-openscofo.wasm"
                "${CMAKE_CURRENT_SOURCE_DIR}/Resources/Score-Editor/tree-sitter/tree-sitter-openscofo.wasm"
        DEPENDS "${GRAMMAR_JS_SRC}"
        COMMENT "Generating Tree-sitter parser for OpenScofo Online Editor and WASM..."
        VERBATIM)

    set(TS_URL
        "https://github.com/tree-sitter/tree-sitter/releases/download/${TREE_SITTER_VERSION}/web-tree-sitter.tar.gz")

    set(TS_ARCHIVE "${CMAKE_BINARY_DIR}/web-tree-sitter.tar.gz")
    set(TS_TEMP_DIR "${CMAKE_BINARY_DIR}/web-tree-sitter-temp")
    set(TS_DEST "${CMAKE_CURRENT_SOURCE_DIR}/Resources/Score-Editor/tree-sitter")

    file(MAKE_DIRECTORY "${TS_TEMP_DIR}")
    file(MAKE_DIRECTORY "${TS_DEST}")

    # Download archive if missing
    if(NOT EXISTS "${TS_ARCHIVE}")
        file(DOWNLOAD "${TS_URL}" "${TS_ARCHIVE}" STATUS download_status)
        list(GET download_status 0 status_code)
        if(NOT status_code EQUAL 0)
            message(FATAL_ERROR "Failed to download web-tree-sitter archive")
        endif()
    endif()

    # Extract
    execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${TS_ARCHIVE}" WORKING_DIRECTORY "${TS_TEMP_DIR}")

    # Verify files exist
    if(NOT EXISTS "${TS_TEMP_DIR}/web-tree-sitter.js" OR NOT EXISTS "${TS_TEMP_DIR}/web-tree-sitter.wasm")
        message(FATAL_ERROR "web-tree-sitter extraction failed")
    endif()

    # Copy required runtime files
    file(COPY "${TS_TEMP_DIR}/web-tree-sitter.js" "${TS_TEMP_DIR}/web-tree-sitter.wasm" DESTINATION "${TS_DEST}")

    add_custom_target(build_online_editor_wasm ALL DEPENDS "${OPENSCOFO_ONLINE_EDITOR_WASM}")

endif()

# ╭──────────────────────────────────────╮
# │                 Lua                  │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_WITH_LUA)
    FetchContent_Declare(
        lua
        GIT_REPOSITORY https://github.com/lua/lua.git
        GIT_TAG ${LUA_VERSION})
    FetchContent_MakeAvailable(lua)

    file(GLOB lua_sources ${lua_SOURCE_DIR}/*.c)
    add_library(OpenScofo_Lua STATIC "${lua_SOURCE_DIR}/onelua.c")
    add_definitions("-DMAKE_LIB")
    target_compile_definitions(OpenScofo_Lua PUBLIC MAKE_LIB)
    target_include_directories(OpenScofo_Lua PUBLIC $<BUILD_INTERFACE:${lua_SOURCE_DIR}>)
    set_target_properties(OpenScofo_Lua PROPERTIES POSITION_INDEPENDENT_CODE ON)

    if(APPLE)
        target_compile_definitions(OpenScofo_Lua PRIVATE LUA_USE_MACOSX)
    elseif(WIN32)
        target_compile_definitions(OpenScofo_Lua PRIVATE LUA_USE_WINDOWS)
    elseif(UNIX)
        target_compile_definitions(OpenScofo_Lua PRIVATE LUA_USE_LINUX)
    endif()

    add_definitions(-DOPENSCOFO_LUA)
else()
    message(STATUS "Lua not included")
endif()

# MIPP
FetchContent_Declare(
    MIPP
    GIT_REPOSITORY https://github.com/aff3ct/MIPP.git
    GIT_TAG master
    SOURCE_SUBDIR __do_not_add__)
FetchContent_MakeAvailable(MIPP)
set(MIPP_INCLUDE_DIRS "${mipp_SOURCE_DIR}/include")

# pffft
FetchContent_Declare(
    pffft
    GIT_REPOSITORY https://github.com/marton78/pffft.git
    GIT_TAG ${PFFFT_VERSION}
    EXCLUDE_FROM_ALL)
if(WIN32)
    # clang targeting the MSVC ABI reports a Clang compiler ID, which makes PFFFT otherwise add the Unix-only libm
    # dependency (m.lib on Windows).
    set(PFFFT_DISABLE_LINK_WITH_M
        ON
        CACHE BOOL "Disable PFFFT's libm dependency on Windows" FORCE)
endif()
FetchContent_MakeAvailable(pffft)

# AudioFile is a header-only WAV/AIFF reader. Keep the declaration above the trainer and test subdirectories so both use
# the same dependency without requiring a system audio-codec development package.
if((OPENSCOFO_TRAINING OR OPENSCOFO_BUILD_TESTS) AND NOT EMSCRIPTEN)
    FetchContent_Declare(
        AudioFile
        GIT_REPOSITORY https://github.com/adamstark/AudioFile.git
        GIT_TAG ${AUDIOFILE_VERSION}
        EXCLUDE_FROM_ALL)
    FetchContent_MakeAvailable(AudioFile)
endif()

# onsetsds
FetchContent_Declare(
    onsetsds_tilde
    GIT_REPOSITORY https://github.com/charlesneimog/onsetsds_tilde.git
    GIT_TAG main
    EXCLUDE_FROM_ALL)
FetchContent_MakeAvailable(onsetsds_tilde)

# spdlog
FetchContent_Declare(
    spdlog
    GIT_REPOSITORY https://github.com/gabime/spdlog.git
    GIT_TAG ${SPDLOG_VERSION})
FetchContent_MakeAvailable(spdlog)

# libonnx
set(BUILD_TESTS OFF)
FetchContent_Declare(
    libonnx
    GIT_REPOSITORY https://github.com/charlesneimog/libonnx.git
    GIT_TAG master)
FetchContent_MakeAvailable(libonnx)

target_compile_options(PFFFT PRIVATE -Wno-cpp)
target_compile_definitions(spdlog PUBLIC SPDLOG_NO_EXCEPTIONS)

# ╭──────────────────────────────────────╮
# │                OpenScofo             │
# ╰──────────────────────────────────────╯
add_library(
    openscofo_forward STATIC
    Sources/OpenScofo/forward/forward.cpp Sources/OpenScofo/forward/inference.cpp
    Sources/OpenScofo/forward/observation.cpp Sources/OpenScofo/forward/pitch.cpp Sources/OpenScofo/forward/tempo.cpp
    Sources/OpenScofo/forward/microstates.cpp)

add_library(
    openscofo_mir STATIC
    Sources/OpenScofo/mir/mir.cpp Sources/OpenScofo/mir/spectral.cpp Sources/OpenScofo/mir/pitch.cpp
    Sources/OpenScofo/mir/features.cpp Sources/OpenScofo/mir/classification.cpp)

add_library(
    openscofo_score STATIC
    Sources/OpenScofo/score/score.cpp Sources/OpenScofo/score/parser.cpp Sources/OpenScofo/score/events.cpp
    Sources/OpenScofo/score/config.cpp Sources/OpenScofo/score/actions.cpp)

target_include_directories(openscofo_forward PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/Sources/OpenScofo")
target_include_directories(openscofo_mir PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/Sources/OpenScofo")
target_include_directories(openscofo_score PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/Sources/OpenScofo")

target_link_libraries(openscofo_forward PRIVATE tree-sitter spdlog onsetsds PFFFT::PFFFT)
target_link_libraries(openscofo_mir PRIVATE spdlog onsetsds PFFFT::PFFFT)
target_link_libraries(openscofo_score PRIVATE tree-sitter score_parser spdlog onsetsds PFFFT::PFFFT)

list(APPEND ScofoSrc Sources/OpenScofo/onnx.cpp)
list(APPEND ScofoSrc Sources/OpenScofo/lua.cpp)
list(APPEND ScofoSrc Sources/OpenScofo/OpenScofo.cpp)
add_library(OpenScofo STATIC ${ScofoSrc})
# set_property(TARGET OpenScofo PROPERTY INTERPROCEDURAL_OPTIMIZATION ${OPENSCOFO_ENABLE_IPO})

target_include_directories(OpenScofo PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/Sources/OpenScofo")
set_target_properties(OpenScofo PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_link_libraries(
    OpenScofo
    PUBLIC openscofo_forward
           openscofo_mir
           openscofo_score
           # score parser
           tree-sitter
           score_parser
           # logging
           spdlog
           # mir
           onsetsds
           onnx
           PFFFT::PFFFT)

# MIR owns an ONNXModel, whose implementation remains in ai.cpp inside the main archive. Include the main archive's
# three object files when linking final binaries so ai.cpp is available before MIR's ONNX references, without a target
# dependency cycle or duplicate compilation.
set_property(TARGET OpenScofo PROPERTY INTERFACE_LINK_LIBRARIES_DIRECT
                                       "$<LINK_LIBRARY:WHOLE_ARCHIVE,$<TARGET_FILE:OpenScofo>>")

if(OPENSCOFO_BUILD_WITH_LUA)
    target_link_libraries(openscofo_forward PRIVATE OpenScofo_Lua)
    target_link_libraries(openscofo_score PRIVATE OpenScofo_Lua)
    target_link_libraries(OpenScofo PUBLIC OpenScofo_Lua)
endif()

if(EMSCRIPTEN)
    target_compile_options(
        OpenScofo
        PUBLIC -Wall
               -Wextra
               -Wshadow
               $<$<CONFIG:Debug>:
               -O0
               -g
               >
               $<$<CONFIG:Release>:
               -O3
               -DNDEBUG
               -ffunction-sections
               -fdata-sections
               >)
    target_compile_options(OpenScofo PRIVATE -fno-exceptions)

elseif(MSVC)
    target_compile_options(
        OpenScofo
        PUBLIC /W4
               /permissive-
               /Zc:__cplusplus
               $<$<CONFIG:Debug>:
               /Od
               /Zi
               >
               $<$<CONFIG:Release>:
               /O2
               /DNDEBUG
               >)

elseif(WIN32)
    target_compile_options(
        OpenScofo
        PUBLIC -Wall
               -Wextra
               -Wshadow
               -Wformat=2
               -Wnull-dereference
               -Weffc++
               $<$<CONFIG:Debug>:
               -O0
               -g
               -fno-omit-frame-pointer
               >
               $<$<CONFIG:Release>:
               -O3
               -DNDEBUG
               -ffunction-sections
               -fdata-sections
               >)
    target_compile_options(OpenScofo PRIVATE -fno-exceptions)

elseif(APPLE)
    find_package(Boost REQUIRED)
    target_link_libraries(OpenScofo PRIVATE Boost::headers)
    target_link_libraries(openscofo_forward PRIVATE Boost::headers)
    target_compile_definitions(OpenScofo PRIVATE USE_BOOST_BESSEL)
    target_compile_definitions(openscofo_forward PRIVATE USE_BOOST_BESSEL)
    target_compile_options(
        OpenScofo
        PUBLIC -Wall
               -Wextra
               -Wshadow
               -Wformat=2
               -Wnull-dereference
               -Weffc++
               -Winit-self
               -fstack-protector-strong
               -ftrapv
               -fstrict-aliasing
               $<$<CONFIG:Debug>:
               -O0
               -g
               -fno-omit-frame-pointer
               >
               $<$<CONFIG:Release>:
               -O3
               -DNDEBUG
               -ffunction-sections
               -fdata-sections
               >)

    target_link_options(OpenScofo PUBLIC $<$<CONFIG:Release>: -Wl,-dead_strip >)
    target_compile_options(OpenScofo PRIVATE -fno-exceptions)
elseif(LINUX) # Linux (GCC or Clang)
    target_compile_options(
        OpenScofo
        PUBLIC -Wall
               -Wextra
               -Wshadow
               -Wformat=2
               -Wnull-dereference
               $<$<CONFIG:Debug>:
               -ggdb
               -Og
               -fno-omit-frame-pointer
               >
               $<$<CONFIG:RelWithDebInfo>:
               -O2
               -ggdb
               -fno-omit-frame-pointer
               >
               $<$<CONFIG:Release>:
               -O3
               -DNDEBUG
               -ffunction-sections
               -fdata-sections
               >)

    if(OPENSCOFO_ENABLE_NATIVE_OPTIMIZATIONS)
        target_compile_options(OpenScofo PUBLIC $<$<CONFIG:Release>:-march=native>)
    endif()

    target_link_options(OpenScofo PUBLIC $<$<CONFIG:Release>:-Wl,--gc-sections;-s>)
    target_compile_options(OpenScofo PRIVATE -fno-exceptions)
else() # Linux (GCC or Clang)
    message(FATAL_ERROR "I don't know what to do")
endif()

# These sources previously inherited OpenScofo's target-specific compile options while they were compiled directly into
# that target. Preserve those options after moving them into internal static libraries.
target_compile_options(openscofo_forward PRIVATE "$<TARGET_PROPERTY:OpenScofo,COMPILE_OPTIONS>")
target_compile_options(openscofo_mir PRIVATE "$<TARGET_PROPERTY:OpenScofo,COMPILE_OPTIONS>")
target_compile_options(openscofo_score PRIVATE "$<TARGET_PROPERTY:OpenScofo,COMPILE_OPTIONS>")

# ╭──────────────────────────────────────╮
# │               Language               │
# ╰──────────────────────────────────────╯
if(NOT EMSCRIPTEN)
    add_library(tree-sitter-openscofo SHARED "${PARSER_OUTPUT}")
endif()

# Native model training is intentionally isolated from the standard inference library.  In particular, CatBoost and the
# audio-file/augmentation dependencies are only configured when this feature is explicitly enabled.
if(OPENSCOFO_TRAINING AND NOT EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Trainer")
endif()

# ╭──────────────────────────────────────╮
# │            Python Module             │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_PY_MODULE AND NOT EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/Python")
endif()

# ╭──────────────────────────────────────╮
# │           PureData Object            │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_PD_OBJECT)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/PureData")
endif()

# ╭──────────────────────────────────────╮
# │             Max Obj                  │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_MAX_OBJECT
   AND NOT LINUX
   AND NOT EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/Max")
    if(APPLE)
        # Max SDK 8.2 force-writes the shared cache entry to 10.11. Restore it in this parent directory as well as in
        # the wrapper directory so targets generated from either scope retain OpenScofo's requested deployment target.
        set(CMAKE_OSX_DEPLOYMENT_TARGET
            "${OPENSCOFO_MACOS_DEPLOYMENT_TARGET}"
            CACHE STRING "Minimum supported macOS version" FORCE)
        set(CMAKE_OSX_DEPLOYMENT_TARGET "${OPENSCOFO_MACOS_DEPLOYMENT_TARGET}")
    endif()
endif()

# ╭──────────────────────────────────────╮
# │            Super Collider            │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_SC_PLUGIN AND NOT EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/SuperCollider")
endif()

# ╭──────────────────────────────────────╮
# │              CSound                  │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_CSOUND_PLUGIN AND NOT EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/CSound")
endif()

# ╭──────────────────────────────────────╮
# │            Vamp Obj                  │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_VAMP_PLUGIN AND NOT EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/Vamp")
endif()

# ╭──────────────────────────────────────╮
# │            WASM Obj                  │
# ╰──────────────────────────────────────╯
if(EMSCRIPTEN)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Sources/Wrappers/Wasm")
endif()

# ╭──────────────────────────────────────╮
# │                Tests                 │
# ╰──────────────────────────────────────╯
if(OPENSCOFO_BUILD_TESTS)
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/Tests")
endif()

if(LINUX)
    include(InstallRequiredSystemLibraries)
    set(CPACK_GENERATOR "STGZ")
    set(CPACK_PACKAGE_NAME "OpenScofo")
    set(CPACK_PACKAGE_VERSION "${PROJECT_VERSION}")
    include(CPack)
endif()
