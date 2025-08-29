add_executable(test241016 
    test241016.cpp
)

target_include_directories(test241016 PRIVATE
    ${CMAKE_SOURCE_DIR}/packages/line/include
)

target_link_libraries(test241016 line)

set_target_properties(test241016 PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)
