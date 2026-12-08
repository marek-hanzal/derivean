#pragma once

#include "GeometryProbe.hpp"
#include "GeometryProbeResult.hpp"
#include "device/service/GraphicsDevice.hpp"

#include <vector>

namespace derivean::application::test {

std::vector<GeometryProbeResult> dispatchGeometryProbes(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUBuffer* planetTopology,
    std::vector<GeometryProbe> probes, const char* shaderPath
);

} // namespace derivean::application::test
