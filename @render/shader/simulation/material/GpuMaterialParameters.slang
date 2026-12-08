#pragma once

struct GpuMaterialParameters {
    float4 densityAndThermodynamics;    // x = refDensity, y = invRefDensity, z = solidusK, w = liquidusK
    float4 rheologyParameters;          // x = model (0=Newtonian,1=VFT,2=Coulomb,3=Solid), y = vftA/refVisc, z = vftB, w = vftC
    float4 dragAndTemperatureBounds;    // x = basalDrag, y = coulombTangent, z = minTempK, w = maxTempK
    float4 opticalSurfaceAndEmission;   // xyz = linearAlbedo, w = thermalEmissivity
    float4 heatCapacityAndConductivity; // x = specificHeat, y = invVolumetricHeatCap, z = conductivity, w = latentHeat
    float4 phaseThermalAndOptical;      // x = solidSpecificHeatCapacityRatio, y = refractiveIndexRelativeToAir, z = hasLiquidPhase, w = reserved
};
