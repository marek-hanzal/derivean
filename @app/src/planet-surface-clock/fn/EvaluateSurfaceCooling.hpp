#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingRequest.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingSession.hpp"

#include <optional>
#include <stop_token>

namespace derivean::engine::threading { class NativeThreadPool; }

namespace derivean::application {

[[nodiscard]] std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request);

[[nodiscard]] std::optional<SurfaceCoolingReadings> sampleSurfaceCooling(SurfaceCoolingSession& session,
    SurfaceCoolingRequest request, std::stop_token stop = {}, simulation::ParallelExecutor executor = {},
    engine::threading::NativeThreadPool* independentWorkers = nullptr);

} // namespace derivean::application
