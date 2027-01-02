// Shared 3-slot fragment uniform buffer bindings for full deferred surface shading passes with identical Metal and
// DXIL sm_6_2 register assignments.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCascadeShadowSampling.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b2, space3);
#else
[[vk::binding(0, 3)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 3)]] ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
[[vk::binding(2, 3)]] ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
#endif
