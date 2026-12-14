#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/Reading.hpp"
#include "planet-view/schema/Selection.hpp"

namespace derivean::engine::test::planetChecks {
inline constexpr world::Vector3Double siteMeters{-2'496'000, 1'872'000, 2'340'000};

planetView::Reading directReading(const planetRun::Snapshot& snapshot, const planetView::Selection& selection);
void checkTracking(const planetRun::Snapshot& snapshot, const planetView::Selection& selection,
                   const planetView::Reading& reading);
double ironPercent(const world::MaterialFields& fields, std::uint32_t point, double massKilograms);
double liquidPercent(const simulation::thermodynamics::ThermodynamicState& state, double massKilograms);
} // namespace derivean::engine::test::planetChecks
