#pragma once

struct SkyDomeUniforms {
    float4x4 cameraRelativeInverseViewProjection;
    float4 sunDirectionAndSolarScale;
    float4 celestialBasisEastOrAxisX;
    float4 celestialBasisUpOrAxisY;
    float4 celestialBasisSouthOrAxisZ;
    float4 atmosphereAndExposure;
    float4 skyAmbientIrradiance;
    float4 sunDirectIrradiance;
    float4 atmosphereObserverPositionAndRadius;
    float4 atmosphericSunDirectionAndPressureScale;
    float4 submergedSunDirection;
};
