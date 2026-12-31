#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::interfaceBackend {

struct InterfaceResourceFunctions {
    decltype(SDL_MapGPUTransferBuffer)& mapTransferBuffer = SDL_MapGPUTransferBuffer;
    decltype(SDL_CreateGPUTexture)& createTexture = SDL_CreateGPUTexture;
    decltype(SDL_CreateGPUBuffer)& createBuffer = SDL_CreateGPUBuffer;
};

} // namespace derivean::render::interfaceBackend
