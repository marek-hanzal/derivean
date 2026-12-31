// Cohesive CatalogShaderCompiler (293 lines): tracks transitive shader dependencies across all 18 catalog turntable,
// hybrid prismatic column meshlet, and macro landscape stages and dispatches parallel live slangc subprocesses.
#include "shader-reload/service/CatalogShaderCompiler.hpp"

#include "shader-reload/fn/CatalogShaderProcess.hpp"

#include <SDL3/SDL_process.h>
#include <SDL3/SDL_properties.h>
#include <SDL3/SDL_stdinc.h>
#include <array>
#include <chrono>
#include <format>
#include <unordered_set>
#include <vector>

namespace derivean::catalog {
namespace {

struct CatalogShaderStageSpecification {
    const char* filename;
    const char* stageName;
    const char* entryPointName;
};

constexpr std::array<CatalogShaderStageSpecification, catalogShaderStageCount> catalogShaderStageSpecifications{{
    {"CatalogTurntable.vert.slang", "vertex", "vertexMain"},
    {"CatalogBakeSpecimenVolume.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableRaymarch.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableResolveLandform.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableResolveColumns.comp.slang", "compute", "computeMain"},
    {"CatalogTurntableShade.frag.slang", "fragment", "fragmentMain"},
    {"CatalogMacroBakeHeightfield.comp.slang", "compute", "computeMain"},
    {"CatalogMacroErodeHeightfield.comp.slang", "compute", "computeMain"},
    {"CatalogMacroBakeOcclusion.comp.slang", "compute", "computeMain"},
    {"CatalogMacroSubdivideQuadtree.comp.slang", "compute", "computeMain"},
    {"CatalogMacroSkyBackdrop.frag.slang", "fragment", "fragmentMain"},
    {"CatalogMacroLandscape.vert.slang", "vertex", "vertexMain"},
    {"CatalogMacroLandscape.frag.slang", "fragment", "fragmentMain"},
    {"CatalogBuildPrismaticColumns.comp.slang", "compute", "computeMain"},
    {"CatalogPrismaticColumnsVisibility.vert.slang", "vertex", "vertexMain"},
    {"CatalogPrismaticColumnsVisibility.frag.slang", "fragment", "fragmentMain"},
    {"CatalogPrismaticColumnsShadow.vert.slang", "vertex", "vertexMain"},
    {"CatalogPrismaticColumnsDepthOnly.frag.slang", "fragment", "fragmentMain"},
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
    const std::filesystem::path catalogShaderDirectory = repositoryRoot / "@catalog/shader";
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
    std::filesystem::remove(launched.outputBytecodePath, filesystemError);

    std::vector<std::string> commandArguments = detail::buildSlangStageCompileArguments(
        slangCompilerExecutable, sourcePath, renderShaderDirectory, catalogShaderDirectory, targetFormat,
        entryPointName, stageName, launched.outputBytecodePath);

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

    std::error_code cleanupError;
    if (exitCode != 0) {
        std::filesystem::remove(launched.outputBytecodePath, cleanupError);
        if (result.errorOutput.empty()) {
            result.errorOutput = std::format("slangc failed for {} (exit code {}).", relativeShaderFilename, exitCode);
        }
        return result;
    }
    const bool bytesRead = detail::readBinaryFileBytes(launched.outputBytecodePath, result.bytecode);
    std::filesystem::remove(launched.outputBytecodePath, cleanupError);
    if (!bytesRead) {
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
    if (repositoryRoot_.empty()) {
        return std::filesystem::file_time_type::min();
    }
    std::unordered_set<std::string> visitedPaths;
    std::filesystem::file_time_type latestTimestamp = std::filesystem::file_time_type::min();
    detail::collectTransitiveModificationTime(sourceFilePath, repositoryRoot_ / "@render/shader",
                                              repositoryRoot_ / "@catalog/shader", visitedPaths, latestTimestamp);
    return latestTimestamp;
}

void CatalogShaderCompiler::captureInitialTimestamps() {
    if (repositoryRoot_.empty()) {
        return;
    }
    const std::filesystem::path shaderRoot = repositoryRoot_ / "@catalog/shader";
    for (const CatalogShaderStageSpecification& specification : catalogShaderStageSpecifications) {
        lastCompiledTimestamps_[specification.filename] =
            computeTransitiveModificationTime(shaderRoot / specification.filename);
    }
}

void CatalogShaderCompiler::commitCompiledTimestamps(const CatalogShaderCompileOutcome& compileOutcome) {
    if (!compileOutcome.succeeded) {
        return;
    }
    for (std::size_t index = 0U; index < catalogShaderStageSpecifications.size(); ++index) {
        if (compileOutcome.compiledStageMask[index]) {
            lastCompiledTimestamps_[catalogShaderStageSpecifications[index].filename] =
                compileOutcome.candidateStageTimestamps[index];
        }
    }
}

CatalogShaderCompileOutcome CatalogShaderCompiler::compileFromDisk(bool forceAllStages) {
    CatalogShaderCompileOutcome outcome{};
    if (repositoryRoot_.empty()) {
        outcome.diagnosticMessage = "Hot-reload unavailable outside repository checkout (running standalone binary).";
        return outcome;
    }
    const auto startClock = std::chrono::steady_clock::now();
    const std::filesystem::path shaderRoot = repositoryRoot_ / "@catalog/shader";

    std::array<bool, catalogShaderStageCount> compileFlags{};
    bool anyDirty = false;
    for (std::size_t index = 0U; index < catalogShaderStageSpecifications.size(); ++index) {
        outcome.candidateStageTimestamps[index] =
            computeTransitiveModificationTime(shaderRoot / catalogShaderStageSpecifications[index].filename);
        compileFlags[index] =
            forceAllStages || outcome.candidateStageTimestamps[index] >
                                  lastCompiledTimestamps_[catalogShaderStageSpecifications[index].filename];
        anyDirty = anyDirty || compileFlags[index];
    }
    if (!anyDirty) {
        // Explicit user hot-reload with no dirty files recompiles the deferred shade stage live (< 450 ms).
        compileFlags[5U] = true;
    }

    std::array<LaunchedShaderCompileProcess, catalogShaderStageCount> launchedProcesses{};
    for (std::size_t index = 0U; index < catalogShaderStageSpecifications.size(); ++index) {
        if (compileFlags[index]) {
            launchedProcesses[index] = launchSingleShaderStageCompile(
                slangCompilerExecutable_, repositoryRoot_, catalogShaderStageSpecifications[index].filename,
                catalogShaderStageSpecifications[index].stageName,
                catalogShaderStageSpecifications[index].entryPointName);
        }
    }

    bool* outcomeFlags[catalogShaderStageCount] = {
        &outcome.recompiledVertex,
        &outcome.recompiledBakeVolume,
        &outcome.recompiledRaymarch,
        &outcome.recompiledResolveLandform,
        &outcome.recompiledResolveColumns,
        &outcome.recompiledShadeFragment,
        &outcome.recompiledMacroBakeHeightfield,
        &outcome.recompiledMacroErodeHeightfield,
        &outcome.recompiledMacroBakeOcclusion,
        &outcome.recompiledMacroSubdivideQuadtree,
        &outcome.recompiledMacroSkyBackdrop,
        &outcome.recompiledMacroLandscapeVertex,
        &outcome.recompiledMacroLandscapeFragment,
        &outcome.recompiledBuildPrismaticColumns,
        &outcome.recompiledPrismaticVisibilityVertex,
        &outcome.recompiledPrismaticVisibilityFragment,
        &outcome.recompiledPrismaticShadowVertex,
        &outcome.recompiledPrismaticDepthOnlyFragment,
    };
    std::vector<std::uint8_t>* outcomeBytes[catalogShaderStageCount] = {
        &outcome.vertexBytecode,
        &outcome.bakeVolumeBytecode,
        &outcome.raymarchBytecode,
        &outcome.resolveLandformBytecode,
        &outcome.resolveColumnsBytecode,
        &outcome.shadeFragmentBytecode,
        &outcome.macroBakeHeightfieldBytecode,
        &outcome.macroErodeHeightfieldBytecode,
        &outcome.macroBakeOcclusionBytecode,
        &outcome.macroSubdivideQuadtreeBytecode,
        &outcome.macroSkyBackdropBytecode,
        &outcome.macroLandscapeVertexBytecode,
        &outcome.macroLandscapeFragmentBytecode,
        &outcome.buildPrismaticColumnsBytecode,
        &outcome.prismaticVisibilityVertexBytecode,
        &outcome.prismaticVisibilityFragmentBytecode,
        &outcome.prismaticShadowVertexBytecode,
        &outcome.prismaticDepthOnlyFragmentBytecode,
    };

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
            outcome.compiledStageMask[index] = true;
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

} // namespace derivean::catalog
