#pragma once
#include <filesystem>
#include <string_view>

namespace derivean::engine::test::planetRestart {
void runPlanet(std::string_view action, const std::filesystem::path& directory, unsigned refinement, std::uint64_t seed,
               std::string_view checkpoint);
} // namespace derivean::engine::test::planetRestart
