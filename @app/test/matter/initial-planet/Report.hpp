#pragma once
#include <optional>

namespace derivean::application::test {
[[nodiscard]] bool saveInitialPlanetReport(const char* destination, unsigned surfaceRefinements,
                                           std::optional<double> originalMassFactor);
} // namespace derivean::application::test
