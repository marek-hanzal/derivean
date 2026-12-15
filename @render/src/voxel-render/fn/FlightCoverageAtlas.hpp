#pragma once
#include "voxel-render/schema/FlightCoverageAtlas.hpp"

namespace derivean::render {
struct FlightTerrain;
struct FlightTransfer;

[[nodiscard]] bool selectFlightCoverageAtlas(FlightCoverageAtlas& atlas, const FlightCoverageAtlas* previous,
                                             const FlightCoveragePlan* published, SDL_GPUTextureFormat format,
                                             const engine::camera::FlightView& view, const FlightTerrain& terrain,
                                             FlightTransfer& transfer, std::size_t remainingBytes);
[[nodiscard]] bool allocateFlightCoverageAtlas(FlightCoverageAtlas& atlas, SDL_GPUDevice* device,
                                               SDL_GPUTextureFormat format);
[[nodiscard]] bool captureFlightBackground(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                                           const FlightCoverageAtlas& atlas);
} // namespace derivean::render
