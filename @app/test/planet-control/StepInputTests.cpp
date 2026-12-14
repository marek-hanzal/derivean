#include "planet/service/PlanetControl.hpp"
#include <array>

namespace derivean::application::test {
namespace {

template <typename Number> consteval bool acceptsStep(bool expected) {
    constexpr bool visibleJump = requires(PlanetControl& planet, Number value) { planet.advance(value); };
    constexpr bool observedJump = requires(PlanetControl& planet, Number value) { planet.advance(value, 1, 3); };
    constexpr bool target = requires(PlanetControl& planet, Number value) { planet.runTo(value); };
    return std::array{visibleJump, observedJump, target} == std::array{expected, expected, expected};
}

static_assert(acceptsStep<int>(true));
static_assert(acceptsStep<std::uint64_t>(true));
static_assert(acceptsStep<bool>(false));
static_assert(acceptsStep<float>(false));
static_assert(acceptsStep<double>(false));

} // namespace
} // namespace derivean::application::test
