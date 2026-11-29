#pragma once

#include <SDL3/SDL.h>

namespace derivean::render {

struct CloudNoiseVolumes {
    SDL_GPUTexture* shapes{};   // 128^3 RGBA8 3D: [heaped, soft, cells, worleys(11)]
    SDL_GPUTexture* details{};  // 32^3  RGBA8 3D: [worleys(4), worleys(8), perlins(4), 1]
    SDL_GPUTexture* levels{};   // 33x1  RGBA8 2D: empirical cover CDF thresholds for [heaped, soft, cells]
};

// Generates the 1:1 tileable 3D Perlin-Worley cloud shape & detail volumes and 33-step cover CDF LUT.
CloudNoiseVolumes createCloudNoiseVolumes(SDL_GPUDevice* device);
void destroyCloudNoiseVolumes(SDL_GPUDevice* device, CloudNoiseVolumes& vols);

} // namespace derivean::render
