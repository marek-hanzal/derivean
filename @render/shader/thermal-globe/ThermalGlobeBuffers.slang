#pragma once

#include "thermal-globe/ThermalGlobeUniforms.slang"

// SDL_CreateGPUShader places the read-only storage buffer after three fragment
// textures on D3D12 (raw bytes) and after the uniform buffer on Metal.
#ifdef DERIVEAN_DXIL
ConstantBuffer<ThermalGlobeUniforms> uniforms : register(b0, space3);
ByteAddressBuffer globeCellVisuals : register(t3, space2);

float4 loadGlobeCellVisual(uint cellIndex) {
    return globeCellVisuals.Load<float4>(cellIndex * 16u);
}

#else
ConstantBuffer<ThermalGlobeUniforms> uniforms;
StructuredBuffer<float4> globeCellVisuals;

float4 loadGlobeCellVisual(uint cellIndex) {
    return globeCellVisuals[cellIndex];
}

#endif
