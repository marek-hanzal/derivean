#pragma once

#include "simulation/surface/transport/SurfaceStencilCell.slang"
#include "simulation/SurfaceCellState.slang"

CompactStencilCell packStencilCell(SurfaceCellState cellState) {
    CompactStencilCell packedCell;
    packedCell.kinematicsAndEnthalpy = float4(
        cellState.depthMomentumTemperature.x,
        cellState.depthMomentumTemperature.y,
        cellState.depthMomentumTemperature.z,
        cellState.enthalpyAndRates.x
    );
    packedCell.thermodynamicsAndBedrock = float4(
        cellState.enthalpyAndRates.w,
        cellState.substrateAndMaterial.x,
        cellState.precisionAndThermodynamics.x,
        0.0
    );
    return packedCell;
}

// Well-balanced reflective outer boundary ghost (LeVeque 2002, §7.3.3): zero normal mass/enthalpy flux,
// exact lake-at-rest pressure balance, and zero non-physical wraparound across opposite 32 km domain edges (#90).
CompactStencilCell makeReflectiveBoundaryGhost(CompactStencilCell interiorCell, bool interfaceAlongEast) {
    CompactStencilCell ghostCell = interiorCell;
    if (interfaceAlongEast) {
        ghostCell.kinematicsAndEnthalpy.y = -interiorCell.kinematicsAndEnthalpy.y;
    } else {
        ghostCell.kinematicsAndEnthalpy.z = -interiorCell.kinematicsAndEnthalpy.z;
    }
    return ghostCell;
}
