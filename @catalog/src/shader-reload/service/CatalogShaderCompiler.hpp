#pragma once

#include "shader-reload/schema/CatalogShaderCompileOutcome.hpp"

#include <filesystem>
#include <string>
#include <unordered_map>

namespace derivean::catalog {

// Tracks transitive shader modification times and invokes slangc in parallel for sub-0.5 s live hot-reload.
class CatalogShaderCompiler {
  public:
    CatalogShaderCompiler();

    [[nodiscard]] bool hasRepositoryRoot() const noexcept {
        return !repositoryRoot_.empty();
    }

    [[nodiscard]] const std::filesystem::path& repositoryRoot() const noexcept {
        return repositoryRoot_;
    }

    [[nodiscard]] const std::string& slangCompilerExecutable() const noexcept {
        return slangCompilerExecutable_;
    }

    [[nodiscard]] CatalogShaderCompileOutcome compileFromDisk(bool forceAllStages);
    void commitCompiledTimestamps(const CatalogShaderCompileOutcome& compileOutcome);
    void captureInitialTimestamps();

  private:
    [[nodiscard]] std::filesystem::file_time_type computeTransitiveModificationTime(
        const std::filesystem::path& sourceFilePath) const;

    std::filesystem::path repositoryRoot_{};
    std::string slangCompilerExecutable_{"slangc"};
    std::unordered_map<std::string, std::filesystem::file_time_type> lastCompiledTimestamps_{};
};

} // namespace derivean::catalog
