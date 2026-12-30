#include "fn/CatalogShaderHotReload.hpp"

#include "fn/CatalogShaderProcessHelpers.hpp"

#include <SDL3/SDL_process.h>
#include <SDL3/SDL_properties.h>
#include <SDL3/SDL_stdinc.h>
#include <array>
#include <chrono>
#include <format>
#include <unordered_set>
#include <vector>

namespace derivean::application::catalog {
namespace {

struct CatalogShaderStageSpecification {
    const char* filename;
    const char* stageName;
    const char* entryPointName;
};

constexpr std::array<CatalogShaderStageSpecification, 5U> catalogShaderStageSpecifications{{
    {"CatalogTurntable.vert.slang", "vertex", "vertexMain"},
    {"CatalogBakeSpecimenVolume.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableRaymarch.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableResolveLandform.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableShade.frag.slang", "fragment", "fragmentMain"},
}};

struct LaunchedShaderCompileProcess {
    SDL_Process* processHandle = nullptr;
    std::filesystem::path outputBytecodePath{};
    std::string launchErrorMessage{};
};

struct SingleStageCompileResult {
    bool succeeded = false;
    std::string errorOutput{};
    std::vector<std::uint8_t> bytecode{};
};

[[nodiscard]] LaunchedShaderCompileProcess launchSingleShaderStageCompile(const std::string& slangCompilerExecutable,
                                                                          const std::filesystem::path& repositoryRoot,
                                                                          const std::string& relativeShaderFilename,
                                                                          const std::string& stageName,
                                                                          const std::string& entryPointName) {
    LaunchedShaderCompileProcess launched{};
    const std::filesystem::path catalogShaderDirectory = repositoryRoot / "@app/test/catalog/shader";
    const std::filesystem::path renderShaderDirectory = repositoryRoot / "@render/shader";
    const std::filesystem::path sourcePath = catalogShaderDirectory / relativeShaderFilename;
    const std::filesystem::path outputDirectory = repositoryRoot / ".out/catalog/hotreload";
    std::error_code filesystemError;
    std::filesystem::create_directories(outputDirectory, filesystemError);

#if defined(__APPLE__)
    constexpr const char* targetFormat = "metallib";
    constexpr const char* targetExtension = ".metallib";
#else
    constexpr const char* targetFormat = "dxil";
    constexpr const char* targetExtension = ".dxil";
#endif
    launched.outputBytecodePath = outputDirectory / (relativeShaderFilename + targetExtension);

    std::vector<std::string> commandArguments{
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
        launched.outputBytecodePath.string(),
    };
#if !defined(__APPLE__)
    commandArguments.emplace_back("-profile");
    commandArguments.emplace_back("sm_6_2");
    commandArguments.emplace_back("-DDERIVEAN_DXIL");
#endif

    std::vector<char*> argumentPointers;
    argumentPointers.reserve(commandArguments.size() + 1U);
    for (std::string& argument : commandArguments) {
        argumentPointers.push_back(argument.data());
    }
    argumentPointers.push_back(nullptr);

    const SDL_PropertiesID processProperties = SDL_CreateProperties();
    if (processProperties == 0U) {
        launched.launchErrorMessage = std::format("Could not allocate process properties: {}", SDL_GetError());
        return launched;
    }
    SDL_SetPointerProperty(processProperties, SDL_PROP_PROCESS_CREATE_ARGS_POINTER,
                           static_cast<void*>(argumentPointers.data()));
    SDL_SetNumberProperty(processProperties, SDL_PROP_PROCESS_CREATE_STDIN_NUMBER, SDL_PROCESS_STDIO_NULL);
    SDL_SetNumberProperty(processProperties, SDL_PROP_PROCESS_CREATE_STDOUT_NUMBER, SDL_PROCESS_STDIO_APP);
    SDL_SetBooleanProperty(processProperties, SDL_PROP_PROCESS_CREATE_STDERR_TO_STDOUT_BOOLEAN, true);

    launched.processHandle = SDL_CreateProcessWithProperties(processProperties);
    SDL_DestroyProperties(processProperties);
    if (launched.processHandle == nullptr) {
        launched.launchErrorMessage = std::format("Could not invoke {}: {}", slangCompilerExecutable, SDL_GetError());
    }
    return launched;
}

[[nodiscard]] SingleStageCompileResult collectSingleShaderStageCompile(LaunchedShaderCompileProcess& launched,
                                                                       const std::string& relativeShaderFilename) {
    SingleStageCompileResult result{};
    if (launched.processHandle == nullptr) {
        result.errorOutput = std::move(launched.launchErrorMessage);
        return result;
    }

    std::size_t outputByteCount = 0U;
    int exitCode = -1;
    void* capturedOutput = SDL_ReadProcess(launched.processHandle, &outputByteCount, &exitCode);
    SDL_DestroyProcess(launched.processHandle);
    launched.processHandle = nullptr;

    if (capturedOutput != nullptr) {
        result.errorOutput.assign(static_cast<const char*>(capturedOutput), outputByteCount);
        SDL_free(capturedOutput);
    }

    if (exitCode != 0) {
        if (result.errorOutput.empty()) {
            result.errorOutput = std::format("slangc failed for {} (exit code {}).", relativeShaderFilename, exitCode);
        }
        return result;
    }
    if (!detail::readBinaryFileBytes(launched.outputBytecodePath, result.bytecode)) {
        result.errorOutput = std::format("Could not read compiled shader {}", launched.outputBytecodePath.string());
        return result;
    }
    result.succeeded = true;
    return result;
}

} // namespace

CatalogShaderCompiler::CatalogShaderCompiler()
    : repositoryRoot_(detail::locateCatalogRepositoryRoot()),
      slangCompilerExecutable_(detail::resolveSlangCompilerPath()) {
    captureInitialTimestamps();
}

std::filesystem::file_time_type CatalogShaderCompiler::computeTransitiveModificationTime(
    const std::filesystem::path& sourceFilePath) const {
    std::unordered_set<std::string> visitedPaths;
    std::filesystem::file_time_type latestTimestamp = std::filesystem::file_time_type::min();
    detail::collectTransitiveModificationTime(sourceFilePath, repositoryRoot_ / "@render/shader",
                                              repositoryRoot_ / "@app/test/catalog/shader", visitedPaths,
                                              latestTimestamp);
    return latestTimestamp;
}

void CatalogShaderCompiler::captureInitialTimestamps() {
    const std::filesystem::path shaderRoot = repositoryRoot_ / "@app/test/catalog/shader";
    for (const CatalogShaderStageSpecification& specification : catalogShaderStageSpecifications) {
        lastCompiledTimestamps_[specification.filename] =
            computeTransitiveModificationTime(shaderRoot / specification.filename);
    }
}

CatalogShaderCompileOutcome CatalogShaderCompiler::compileFromDisk(bool forceAllStages) {
    CatalogShaderCompileOutcome outcome{};
    const auto startClock = std::chrono::steady_clock::now();
    const std::filesystem::path shaderRoot = repositoryRoot_ / "@app/test/catalog/shader";

    std::array<std::filesystem::file_time_type, 5U> currentTimes{};
    std::array<bool, 5U> compileFlags{};
    bool anyDirty = false;
    for (std::size_t index = 0U; index < catalogShaderStageSpecifications.size(); ++index) {
        currentTimes[index] =
            computeTransitiveModificationTime(shaderRoot / catalogShaderStageSpecifications[index].filename);
        compileFlags[index] =
            forceAllStages ||
            currentTimes[index] > lastCompiledTimestamps_[catalogShaderStageSpecifications[index].filename];
        anyDirty = anyDirty || compileFlags[index];
    }
    if (!anyDirty) {
        // Explicit user hot-reload with no dirty files recompiles the deferred shade stage live (< 400 ms).
        compileFlags[4U] = true;
    }

    std::array<LaunchedShaderCompileProcess, 5U> launchedProcesses{};
    for (std::size_t index = 0U; index < catalogShaderStageSpecifications.size(); ++index) {
        if (compileFlags[index]) {
            launchedProcesses[index] = launchSingleShaderStageCompile(
                slangCompilerExecutable_, repositoryRoot_, catalogShaderStageSpecifications[index].filename,
                catalogShaderStageSpecifications[index].stageName,
                catalogShaderStageSpecifications[index].entryPointName);
        }
    }

    bool* outcomeFlags[5] = {&outcome.recompiledVertex, &outcome.recompiledBakeVolume, &outcome.recompiledRaymarch,
                             &outcome.recompiledResolveLandform, &outcome.recompiledShadeFragment};
    std::vector<std::uint8_t>* outcomeBytes[5] = {&outcome.vertexBytecode, &outcome.bakeVolumeBytecode,
                                                  &outcome.raymarchBytecode, &outcome.resolveLandformBytecode,
                                                  &outcome.shadeFragmentBytecode};

    bool allSucceeded = true;
    std::string combinedErrors;
    for (std::size_t index = 0U; index < catalogShaderStageSpecifications.size(); ++index) {
        if (!compileFlags[index]) {
            continue;
        }
        SingleStageCompileResult stageResult =
            collectSingleShaderStageCompile(launchedProcesses[index], catalogShaderStageSpecifications[index].filename);
        if (stageResult.succeeded) {
            *outcomeFlags[index] = true;
            *outcomeBytes[index] = std::move(stageResult.bytecode);
            lastCompiledTimestamps_[catalogShaderStageSpecifications[index].filename] = currentTimes[index];
        } else {
            allSucceeded = false;
            combinedErrors += stageResult.errorOutput;
        }
    }

    outcome.elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startClock).count();
    outcome.succeeded = allSucceeded;
    if (!allSucceeded) {
        outcome.diagnosticMessage = std::move(combinedErrors);
    }
    return outcome;
}

} // namespace derivean::application::catalog
