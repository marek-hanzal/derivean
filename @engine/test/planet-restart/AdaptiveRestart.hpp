#pragma once
#include <filesystem>
#include <string_view>

namespace derivean::engine::test::planetRestart {
void runAdaptive(std::string_view action, const std::filesystem::path& directory);
} // namespace derivean::engine::test::planetRestart
