#pragma once

#include "shadow/type/ShadowVertexUniforms.hpp"
#include <cstdint>

namespace derivean::render::world {

struct ShadowDomainDrawCommand {
    ShadowVertexUniforms uniforms{};
    std::uint32_t vertexCount = 0U;
};

} // namespace derivean::render::world
