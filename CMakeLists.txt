cmake_minimum_required(VERSION 3.10)

if (TARGET_CPU STREQUAL "x86" AND NOT CMAKE_GENERATOR MATCHES "Visual Studio")
    set(CMAKE_CXX_FLAGS_INIT "-m32")
endif()

project(numerical_mathematics_methods LANGUAGES CXX)

# Set compiler options.
if (MSVC)
    add_compile_options(/W4)
else ()
    if (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        add_compile_options(-Wall -Wextra -pedantic -fconstexpr-steps=1000000000)
    else ()
        add_compile_options(-Wall -Wextra -pedantic -fconstexpr-loop-limit=1000000000)
    endif()
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if (NOT ((TARGET_CPU STREQUAL "amd64" AND CMAKE_SIZEOF_VOID_P EQUAL 8)
      OR (TARGET_CPU STREQUAL "x86" AND CMAKE_SIZEOF_VOID_P EQUAL 4)))
    message(FATAL_ERROR "Unsupported CPU or compiler architecture mismatch: ${TARGET_CPU}")
endif()

# Include sub-projects.
add_subdirectory(Source)

enable_testing()
add_test(NAME runge_kutta
    COMMAND "${CMAKE_COMMAND}" "-DPROGRAM=$<TARGET_FILE:numerical_mathematics_methods>"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/Tests/runge_kutta.cmake")
set_tests_properties(runge_kutta PROPERTIES TIMEOUT 300)
