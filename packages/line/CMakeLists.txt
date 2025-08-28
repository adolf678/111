add_library(line SHARED
    src/line.cpp
)

target_include_directories(line PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

set_target_properties(line PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
    ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin
)