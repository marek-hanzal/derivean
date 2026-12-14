#pragma once
#include <filesystem>
#include <string_view>

namespace derivean::engine::test::planetRestart {
void runEvent(std::string_view action, const std::filesystem::path& directory, std::string_view scenario,
              std::string_view checkpoint);
} // namespace derivean::engine::test::planetRestart
