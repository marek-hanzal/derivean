#pragma once

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::interior::differentiation {

bool verifyCrustDifferentiation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyCrustMassCap(const render::device::GraphicsDevice& graphicsDevice);
bool verifyEquilibriumBatchMelting(const render::device::GraphicsDevice& graphicsDevice);
bool verifyNearSolidusMeltSupply(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::interior::differentiation
