#pragma once
#include "FieldEvidence.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "matter-query/schema/VolumeReading.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"

namespace derivean::engine::test::planetRestart {
namespace refinementControl = simulation::refinement;

struct TransferControl {
    unsigned energyDensityPerUnitRate;
};

using AffineStore = execution::SampleStore<simulation::time::SampleTime, TransferControl>;

inline constexpr world::Vector3Double bodyOriginMeters{64, -32, 16};
inline constexpr world::Vector3Double detachedOriginMeters{66, -32, 16};
inline constexpr unsigned transferScale = 54;
inline constexpr world::SpatialLayout affineLayout{{{63, -33, 14}, {68, -30, 19}}, 0.5, 1024};

AffineStore::Sample startAffineBody();
refinementControl::RefinementInputs affineInputs(bool nextInterval, bool reverse, TransferControl control);
void observeAffineBody(FieldEvidence& evidence, const AffineStore::Sample& sample, bool reverse, bool transferred);
} // namespace derivean::engine::test::planetRestart
