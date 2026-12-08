#pragma once

struct SurfaceStepUniforms {
    float4 domainSpacingsMeters;
    float4 domainReferenceDepthsMeters;
    float4 domainStepDeltaSeconds;
    float4 physicsParameters; // x = gravity, y = minimumTurbulentDragCoefficient, z = coriolisParameter, w = reserved
};
