#pragma once
#include <filesystem>

namespace derivean::simulation::planet {
struct CheckpointOptions {
    std::filesystem::path load;
    std::filesystem::path save;
    std::size_t residentBlocks{6}; // One complete spherical slice.
};
} // namespace derivean::simulation::planet
