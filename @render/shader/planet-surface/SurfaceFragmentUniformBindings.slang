// Shared 4-slot fragment uniform buffer bindings for opaque PlanetSurface (Scale B) and VolumetricTerrain (Scale C)
// fragment passes with identical Metal and DXIL sm_6_2 register assignments.
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCascadeShadowSampling.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms : register(b2, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b3, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms;
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
#endif
