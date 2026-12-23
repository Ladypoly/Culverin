add_library(culverin_native_fracture
    OBJECT
        Fracture.cpp
        Fracture.hpp
        Geometry.hpp
        Parts.cpp
        Parts.hpp
        Prepare.cpp
)
target_link_libraries(
    culverin_native_fracture
    PRIVATE culverin_native_common culverin_native_cpp
)
culverin_configure_compile_target(culverin_native_fracture)
# Shards are closed because equal input gives equal bits. Source options come after the
# target's -ffast-math.
set_source_files_properties(
    Fracture.cpp Parts.cpp Prepare.cpp
    PROPERTIES COMPILE_OPTIONS "-fno-fast-math;-ffp-contract=off"
)
