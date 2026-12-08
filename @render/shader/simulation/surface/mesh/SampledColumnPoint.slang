#pragma once

struct SampledColumnPoint {
    float continuousCurvedHeight;
    float quantizedCurvedHeight;
    float rawElevationOffset;
    float quantizedOffset;
    float temperatureKelvin;
    float gpuMaterialIndex;
    bool usesRigidBlocks;
};
