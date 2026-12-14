#include "planet/service/PlanetControl.hpp"

namespace derivean::application::test {
namespace {

template <typename Number> consteval bool acceptsStep(bool expected) {
    return requires(PlanetControl& planet, Number value) { planet.advance(value); } == expected&&
               requires(PlanetControl & planet, Number value)
    {
        planet.advance(value, 1, 3);
    }
    == expected&&
            requires(PlanetControl & planet, Number value)
    {
        planet.runTo(value);
    }
    == expected;
}

static_assert(acceptsStep<int>(true));
static_assert(acceptsStep<std::uint64_t>(true));
static_assert(acceptsStep<bool>(false));
static_assert(acceptsStep<float>(false));
static_assert(acceptsStep<double>(false));

} // namespace
} // namespace derivean::application::test
