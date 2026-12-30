#pragma once

#include <SDL3/SDL.h>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

namespace derivean::application::catalog::detail {

[[nodiscard]] inline bool directoryHasCatalogShaders(const std::filesystem::path& candidateRoot) noexcept {
    std::error_code error;
    return std::filesystem::is_regular_file(candidateRoot / "@app/test/catalog/shader/CatalogTurntableShade.frag.slang",
                                            error) &&
           std::filesystem::is_directory(candidateRoot / "@render/shader", error);
}

[[nodiscard]] inline std::filesystem::path searchAncestorsForRepositoryRoot(std::filesystem::path probe) {
    for (int depth = 0; depth < 6 && !probe.empty(); ++depth) {
        if (directoryHasCatalogShaders(probe)) {
            return probe;
        }
        const std::filesystem::path parent = probe.parent_path();
        if (parent == probe) {
            break;
        }
        probe = parent;
    }
    return {};
}

[[nodiscard]] inline std::filesystem::path locateCatalogRepositoryRoot() {
    std::error_code error;
    if (std::filesystem::path fromCurrent = searchAncestorsForRepositoryRoot(std::filesystem::current_path(error));
        !fromCurrent.empty()) {
        return fromCurrent;
    }
    if (const char* basePath = SDL_GetBasePath(); basePath != nullptr && *basePath != '\0') {
        if (std::filesystem::path fromExecutable = searchAncestorsForRepositoryRoot(std::filesystem::path(basePath));
            !fromExecutable.empty()) {
            return fromExecutable;
        }
    }
    return std::filesystem::current_path(error);
}

[[nodiscard]] inline std::string resolveSlangCompilerPath() {
    if (const char* environmentPath = std::getenv("SLANGC"); environmentPath != nullptr && *environmentPath != '\0') {
        return std::string{environmentPath};
    }
    std::error_code error;
    const auto probeMiseSlangDirectory = [&](const std::filesystem::path& miseInstalls,
                                             const std::filesystem::path& binaryRelativePath) -> std::string {
        if (!std::filesystem::is_directory(miseInstalls, error)) {
            return {};
        }
        std::vector<std::filesystem::path> versions;
        for (const auto& entry : std::filesystem::directory_iterator(miseInstalls, error)) {
            const std::filesystem::path candidate = entry.path() / binaryRelativePath;
            if (std::filesystem::is_regular_file(candidate, error)) {
                versions.push_back(candidate);
            }
        }
        if (versions.empty()) {
            return {};
        }
        std::sort(versions.begin(), versions.end());
        return versions.back().string();
    };
#if defined(_WIN32)
    if (const char* localApplicationData = std::getenv("LOCALAPPDATA");
        localApplicationData != nullptr && *localApplicationData != '\0') {
        const std::string resolved = probeMiseSlangDirectory(
            std::filesystem::path(localApplicationData) / "mise/installs/github-shader-slang-slang", "bin/slangc.exe");
        if (!resolved.empty()) {
            return resolved;
        }
    }
    return "slangc.exe";
#else
    if (const char* homeDirectory = std::getenv("HOME"); homeDirectory != nullptr && *homeDirectory != '\0') {
        const std::string resolved = probeMiseSlangDirectory(std::filesystem::path(homeDirectory) /
                                                                 ".local/share/mise/installs/github-shader-slang-slang",
                                                             "bin/slangc");
        if (!resolved.empty()) {
            return resolved;
        }
    }
    return "slangc";
#endif
}

[[nodiscard]] inline std::vector<std::string> buildSlangStageCompileArguments(
    const std::string& slangCompilerExecutable, const std::filesystem::path& sourcePath,
    const std::filesystem::path& renderShaderDirectory, const std::filesystem::path& catalogShaderDirectory,
    const char* targetFormat, const std::string& entryPointName, const std::string& stageName,
    const std::filesystem::path& outputPath) {
    std::vector<std::string> arguments{
        slangCompilerExecutable,
        sourcePath.string(),
        "-I",
        renderShaderDirectory.string(),
        "-I",
        catalogShaderDirectory.string(),
        "-matrix-layout-column-major",
        "-target",
        targetFormat,
        "-entry",
        entryPointName,
        "-stage",
        stageName,
        "-o",
        outputPath.string(),
    };
#if !defined(__APPLE__)
    arguments.emplace_back("-profile");
    arguments.emplace_back("sm_6_2");
    arguments.emplace_back("-DDERIVEAN_DXIL");
#endif
    return arguments;
}

[[nodiscard]] inline bool readBinaryFileBytes(const std::filesystem::path& filePath,
                                              std::vector<std::uint8_t>& bytesOut) {
    std::ifstream inputStream(filePath, std::ios::binary | std::ios::ate);
    if (!inputStream) {
        return false;
    }
    const std::streamsize byteCount = inputStream.tellg();
    if (byteCount <= 0) {
        return false;
    }
    bytesOut.resize(static_cast<std::size_t>(byteCount));
    inputStream.seekg(0, std::ios::beg);
    return static_cast<bool>(inputStream.read(reinterpret_cast<char*>(bytesOut.data()), byteCount));
}

[[nodiscard]] inline std::string_view extractQuotedIncludePath(std::string_view line) noexcept {
    const std::size_t includePosition = line.find("#include");
    if (includePosition == std::string_view::npos) {
        return {};
    }
    const std::size_t firstQuote = line.find('"', includePosition + 8U);
    if (firstQuote == std::string_view::npos) {
        return {};
    }
    const std::size_t secondQuote = line.find('"', firstQuote + 1U);
    if (secondQuote == std::string_view::npos || secondQuote <= firstQuote + 1U) {
        return {};
    }
    return line.substr(firstQuote + 1U, secondQuote - firstQuote - 1U);
}

inline void collectTransitiveModificationTime(const std::filesystem::path& filePath,
                                              const std::filesystem::path& renderShaderDirectory,
                                              const std::filesystem::path& catalogShaderDirectory,
                                              std::unordered_set<std::string>& visitedPaths,
                                              std::filesystem::file_time_type& latestTimestampInOut) {
    std::error_code error;
    const std::string key = std::filesystem::weakly_canonical(filePath, error).string();
    if (!visitedPaths.insert(key).second) {
        return;
    }
    const auto fileTime = std::filesystem::last_write_time(filePath, error);
    if (!error && fileTime > latestTimestampInOut) {
        latestTimestampInOut = fileTime;
    }
    std::ifstream inputStream(filePath);
    if (!inputStream) {
        return;
    }
    std::string line;
    while (std::getline(inputStream, line)) {
        const std::string_view relativeInclude = extractQuotedIncludePath(line);
        if (relativeInclude.empty()) {
            continue;
        }
        const std::filesystem::path catalogCandidate = catalogShaderDirectory / relativeInclude;
        const std::filesystem::path renderCandidate = renderShaderDirectory / relativeInclude;
        if (std::filesystem::is_regular_file(catalogCandidate, error)) {
            collectTransitiveModificationTime(catalogCandidate, renderShaderDirectory, catalogShaderDirectory,
                                              visitedPaths, latestTimestampInOut);
        } else if (std::filesystem::is_regular_file(renderCandidate, error)) {
            collectTransitiveModificationTime(renderCandidate, renderShaderDirectory, catalogShaderDirectory,
                                              visitedPaths, latestTimestampInOut);
        }
    }
}

} // namespace derivean::application::catalog::detail
