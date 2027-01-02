#pragma once

#include "unified-memory/schema/UnifiedMemoryCapabilities.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::unifiedMemory {

// Probes hardware unified-memory (Apple Silicon Metal MTLStorageModeShared) and Resizable BAR / GPU upload heap
// (Windows Direct3D 12 GPUUploadHeapSupported / UMA and Vulkan DEVICE_LOCAL | HOST_VISIBLE) capabilities strictly
// through public platform APIs without accessing private SDL_GPU internals.
[[nodiscard]] UnifiedMemoryCapabilities detectUnifiedMemoryCapabilities(SDL_GPUDevice* gpuDevice) noexcept;

// Returns a stable human-readable identifier for logging and telemetry diagnostics.
[[nodiscard]] const char* describeUnifiedMemoryArchitecture(UnifiedMemoryArchitectureKind architectureKind) noexcept;

} // namespace derivean::render::unifiedMemory
