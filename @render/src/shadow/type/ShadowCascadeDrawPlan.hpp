#pragma once

#include "shadow/type/ShadowDomainDrawCommand.hpp"
#include "shadow/type/ShadowFragmentUniforms.hpp"
#include <array>
#include <cstdint>

namespace derivean::render::world {

struct ShadowCascadeDrawPlan {
    ShadowFragmentUniforms fragmentUniforms{};
    std::array<std::array<ShadowDomainDrawCommand, 2>, kShadowCascadeCount> cascadeDraws{};
    std::array<std::uint32_t, kShadowCascadeCount> cascadeDrawCounts{};
    bool shadowsActive = false;
};

} // namespace derivean::render::world
