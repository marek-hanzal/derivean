#pragma once

#include "thermoelastic-strip/schema/ThermalStrainSample.hpp"
#include "thermoelastic-strip/schema/ThermoelasticStripResponse.hpp"

#include <span>

namespace derivean::simulation::thermoelasticStrip {

// Increasing depths along one homogeneous section, with a linear free strain
// between samples. Free ends may shorten and bend. Held ends retain their
// mean separation and may still rotate.
[[nodiscard]] ThermoelasticStripResponse evaluateThermoelasticStrip(std::span<const ThermalStrainSample> samples,
                                                                    double youngModulusPascals) noexcept;

} // namespace derivean::simulation::thermoelasticStrip
