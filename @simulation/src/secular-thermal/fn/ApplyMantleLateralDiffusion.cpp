#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"

#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/DiffuseSingleMantleColumnField.hpp"
#include "secular-thermal/fn/ValidateDualLayerMantleFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::secularThermal {

bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid, std::span<const double> edgeDiffusionLengthSquaredMetersSquared,
    std::span<const double> upperMantleColumnMasses, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut, std::span<double> lowerMantleRadiogenicMassesInOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    bool diffuseRadiogenic = false;
    if (cellCount == 0U || grid.totalSurfaceAreaSquareMeters <= 0.0 ||
        edgeDiffusionLengthSquaredMetersSquared.size() != edgeCount || upperMantleColumnMasses.size() != cellCount ||
        upperMantleEnthalpiesInOut.size() != cellCount || lowerMantleEnthalpiesInOut.size() != cellCount ||
        workspace.preparedGridPointer != &grid || workspace.preparedCellCount != cellCount ||
        workspace.preparedEdgeCount != edgeCount ||
        !areOptionalRadiogenicSpansValid(cellCount, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut,
                                         diffuseRadiogenic)) {
        return false;
    }

    bool anyPositiveDiffusion = false;
    for (const double edgeLengthSquared : edgeDiffusionLengthSquaredMetersSquared) {
        if (!std::isfinite(edgeLengthSquared) || edgeLengthSquared < 0.0) {
            return false;
        }
        if (edgeLengthSquared > 0.0) {
            anyPositiveDiffusion = true;
        }
    }

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellMass = upperMantleColumnMasses[cellIndex];
        if (!std::isfinite(cellMass) || cellMass <= 0.0 || !std::isfinite(upperMantleEnthalpiesInOut[cellIndex]) ||
            !std::isfinite(lowerMantleEnthalpiesInOut[cellIndex]) ||
            (diffuseRadiogenic && (!std::isfinite(upperMantleRadiogenicMassesInOut[cellIndex]) ||
                                   !std::isfinite(lowerMantleRadiogenicMassesInOut[cellIndex])))) {
            return false;
        }
    }
    if (!anyPositiveDiffusion) {
        return true;
    }

    // Mass ratios are normalized strictly inside each connected component by `diffuseSingleMantleColumnField` so
    // disconnected remote mass changes never perturb an isolated component's arithmetic by even 1 ULP.
    workspace.hasBuiltWeightedOperator = false;
    bool builtWeightedUpperOperator = false;
    const bool upperSucceeded =
        diffuseSingleMantleColumnField(grid, edgeDiffusionLengthSquaredMetersSquared, upperMantleColumnMasses, false,
                                       mantleImplicitDiffusionRelativeTolerance, upperMantleEnthalpiesInOut,
                                       workspace.upperSpecificEnthalpies, workspace, &builtWeightedUpperOperator) &&
        (!diffuseRadiogenic || diffuseSingleMantleColumnField(
                                   grid, edgeDiffusionLengthSquaredMetersSquared, upperMantleColumnMasses,
                                   builtWeightedUpperOperator, mantleImplicitDiffusionRelativeTolerance,
                                   upperMantleRadiogenicMassesInOut, workspace.upperSpecificRadiogenic, workspace));
    workspace.hasBuiltWeightedOperator = false;
    bool builtWeightedLowerOperator = false;
    const bool lowerSucceeded =
        upperSucceeded &&
        diffuseSingleMantleColumnField(grid, edgeDiffusionLengthSquaredMetersSquared, {}, false,
                                       mantleImplicitDiffusionRelativeTolerance, lowerMantleEnthalpiesInOut,
                                       workspace.lowerSpecificEnthalpies, workspace, &builtWeightedLowerOperator) &&
        (!diffuseRadiogenic ||
         diffuseSingleMantleColumnField(grid, edgeDiffusionLengthSquaredMetersSquared, {}, builtWeightedLowerOperator,
                                        mantleImplicitDiffusionRelativeTolerance, lowerMantleRadiogenicMassesInOut,
                                        workspace.lowerSpecificRadiogenic, workspace));
    workspace.hasBuiltWeightedOperator = false;
    if (!lowerSucceeded) {
        return false;
    }

    std::copy(workspace.upperSpecificEnthalpies.begin(), workspace.upperSpecificEnthalpies.end(),
              upperMantleEnthalpiesInOut.begin());
    std::copy(workspace.lowerSpecificEnthalpies.begin(), workspace.lowerSpecificEnthalpies.end(),
              lowerMantleEnthalpiesInOut.begin());
    if (diffuseRadiogenic) {
        std::copy(workspace.upperSpecificRadiogenic.begin(), workspace.upperSpecificRadiogenic.end(),
                  upperMantleRadiogenicMassesInOut.begin());
        std::copy(workspace.lowerSpecificRadiogenic.begin(), workspace.lowerSpecificRadiogenic.end(),
                  lowerMantleRadiogenicMassesInOut.begin());
    }
    return true;
}

bool applyConservativeMantleLateralDiffusion(
    const sphere::VoronoiSphereGrid& grid, double diffusionLengthSquaredMetersSquared,
    std::span<const double> upperMantleColumnMasses, std::span<double> upperMantleEnthalpiesInOut,
    std::span<double> lowerMantleEnthalpiesInOut, MantleConvectionWorkspace& workspace,
    std::span<double> upperMantleRadiogenicMassesInOut, std::span<double> lowerMantleRadiogenicMassesInOut) noexcept {
    if (workspace.preparedGridPointer != &grid || workspace.preparedEdgeCount != grid.edges.size() ||
        !std::isfinite(diffusionLengthSquaredMetersSquared) || diffusionLengthSquaredMetersSquared < 0.0) {
        return false;
    }
    std::fill(workspace.edgeDiffusionLengthSquaredMetersSquared.begin(),
              workspace.edgeDiffusionLengthSquaredMetersSquared.end(), diffusionLengthSquaredMetersSquared);
    return applyConservativeMantleLateralDiffusion(
        grid, workspace.edgeDiffusionLengthSquaredMetersSquared, upperMantleColumnMasses, upperMantleEnthalpiesInOut,
        lowerMantleEnthalpiesInOut, workspace, upperMantleRadiogenicMassesInOut, lowerMantleRadiogenicMassesInOut);
}

} // namespace derivean::simulation::secularThermal
