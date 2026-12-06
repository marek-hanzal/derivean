-- Authoritative playable world, voxel surface layers (1/8 m + 1/16 vertical), globe projection, and camera (`derivean-engine`).

add_requires("glm 1.0.3")

target("derivean-engine")
    set_kind("static")
    set_languages("cxx20")
    add_files("src/**.cpp")
    add_includedirs("src", {public = true})
    add_deps("derivean-simulation")
    add_packages("glm", {public = true})
