#pragma once

#include "crustal-surface/fn/BuildThinShellPlateOperator.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Barycentrically interpolates continuous 3D mantle/lithosphere fields onto the L_surface 2D crustal tier.
void populateThinShellInputs(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                             const world::MaterialFields& fields,
                             std::span<const thermodynamics::ThermodynamicState> states,
                             const SpeciesPropertyLookup& lookup, const MantleColumnCouplingInputs& mantleInputs,
                             const CrustalSurfaceState& workingState, const CrustalSurfaceConfiguration& configuration,
                             ThinShellCellInputs& thinShellInputsOut, std::vector<double>& upperMantleTemperaturesOut,
                             std::vector<double>& upperMantleDensitiesOut, std::vector<double>& dynamicTopographyOut,
                             std::vector<double>& thermalLithosphereThicknessesOut,
                             std::vector<double>* thermalNegativeBuoyancyMassOut = nullptr,
                             core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
