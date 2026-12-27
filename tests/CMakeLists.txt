# Unit tests for SOFT (the "deep" tests), built when configuring with
#
#   cmake .. -DBUILD_TESTS=ON
#
# and run with
#
#   ./tests/softtests all

set(deep "${CMAKE_CURRENT_SOURCE_DIR}/deep")

# All unit test sources. The files 'Test_ConeProjection_tbl<N>.cpp' are
# excluded since they are #include'd by 'Test_ConeProjection_tbls.cpp', which
# in turn is #include'd by 'Test_ConeProjection.cpp'.
file(GLOB_RECURSE test_sources CONFIGURE_DEPENDS "${deep}/*.cpp")
list(FILTER test_sources EXCLUDE REGEX "Test_ConeProjection_tbl(s|[0-9]+)\\.cpp$")

# The tests are linked against the same sources as 'soft' (except for
# 'Main.cpp', which contains SOFT's main() function), so take the list from
# the 'soft' target instead of repeating it here.
get_target_property(soft_sources soft SOURCES)
list(FILTER soft_sources EXCLUDE REGEX "/src/Main\\.cpp$")

add_executable(softtests ${test_sources} ${soft_sources})
target_include_directories(softtests PRIVATE "${deep}")

# Imported targets are only visible in the directory where they were found.
find_package(OpenMP REQUIRED)
if (NOT OFFICIAL_MATLAB)
    find_package(HDF5 COMPONENTS CXX REQUIRED)
endif ()

# Compile and link with the same settings as 'soft'. The libraries, include
# directories etc. are set on 'soft' in 'src/CMakeLists.txt'.
target_include_directories(softtests PRIVATE $<TARGET_PROPERTY:soft,INCLUDE_DIRECTORIES>)
target_compile_definitions(softtests PRIVATE $<TARGET_PROPERTY:soft,COMPILE_DEFINITIONS>)
target_link_libraries(softtests PRIVATE $<TARGET_PROPERTY:soft,LINK_LIBRARIES>)

foreach(prop CXX_STANDARD CXX_STANDARD_REQUIRED COMPILE_FLAGS LINK_FLAGS)
    get_target_property(value soft ${prop})
    if (NOT value STREQUAL "value-NOTFOUND")
        set_target_properties(softtests PROPERTIES ${prop} "${value}")
    endif ()
endforeach()
