#pragma once
#include "globe/Readback.hpp"

namespace derivean::application::test::globe {
void checkLightRoute();
void checkStellarSky(Graphics& graphics, const engine::planetView::Source& source);
} // namespace derivean::application::test::globe
