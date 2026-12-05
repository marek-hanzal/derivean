#pragma once

#include "isostasy/type/FlexureSolveStatus.hpp"

#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }
namespace derivean::mantle {
struct MantleInterpolation;
struct MantleState;
} // namespace derivean::mantle
namespace derivean::ocean { struct OceanState; }
namespace derivean::rheology { struct LidState; }
namespace derivean::tectonics {
struct CrustState;
struct TectonicsState;
} // namespace derivean::tectonics

namespace derivean::isostasy {

struct TopographyState;

struct SurfaceElevationContext {
    const grid::IcoGrid& grid;
    TopographyState& topography;
    tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const tectonics::TectonicsState& tectonics;
    const mantle::MantleState& mantle;
    std::span<const mantle::MantleInterpolation> mantleCellSamples;
    const ocean::OceanState& ocean;
    std::span<const double> freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    std::span<const float> mantleTemp;
    double ageYears{};
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double lithosphereM{};
    std::span<const float> giaIceLoadM{};
};

FlexureSolveStatus updateElevation(const SurfaceElevationContext& ctx, core::Workers* workers = nullptr);

} // namespace derivean::isostasy
