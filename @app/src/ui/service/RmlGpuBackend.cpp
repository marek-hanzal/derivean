// Cohesive RmlUi 6.3 SystemInterface (SDL3), FileInterface (embedded binary), and RenderInterface (SDL_GPU) (~330 lines).
#include "ui/service/RmlGpuBackend.hpp"
#include "gpu/type/GpuContext.hpp"
#include "resource/fn/AppResources.hpp"

#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstring>

namespace derivean::app {
namespace {

struct alignas(16) UiVertUniforms {
    glm::mat4 proj{1.0f};
    glm::vec4 translateAndFlags{};
};

struct alignas(16) UiFragUniforms {
    glm::vec4 flags{};
};

std::string normalizePath(const Rml::String& raw) {
    std::string s = raw;
    while (!s.empty() && (s.front() == '/' || s.front() == '.')) {
        if (s.starts_with("./")) s.erase(0, 2);
        else if (s.front() == '/') s.erase(0, 1);
        else break;
    }
    return s;
}

} // namespace

double RmlSdlSystem::GetElapsedTime() {
    return double(SDL_GetTicksNS()) * 1e-9;
}

bool RmlSdlSystem::LogMessage(Rml::Log::Type type, const Rml::String& message) {
    if (type == Rml::Log::LT_ERROR || type == Rml::Log::LT_ASSERT) {
        std::fprintf(stderr, "[rmlui] %s\n", message.c_str());
    }
    return true;
}

void RmlSdlSystem::SetClipboardText(const Rml::String& text) {
    SDL_SetClipboardText(text.c_str());
}

void RmlSdlSystem::GetClipboardText(Rml::String& text) {
    if (char* raw = SDL_GetClipboardText()) {
        text = raw;
        SDL_free(raw);
    } else {
        text.clear();
    }
}

Rml::FileHandle RmlEmbeddedFiles::Open(const Rml::String& path) {
    const std::string key = normalizePath(path);
    const AppResourceView res = getAppResource(key);
    if (res.empty()) {
        std::fprintf(stderr, "[rmlui] Missing embedded UI asset: %s\n", key.c_str());
        return 0;
    }
    const Rml::FileHandle handle = nextHandle_++;
    open_[handle] = {res.data, res.size, 0};
    return handle;
}

void RmlEmbeddedFiles::Close(Rml::FileHandle file) {
    open_.erase(file);
}

size_t RmlEmbeddedFiles::Read(void* buffer, size_t size, Rml::FileHandle file) {
    auto it = open_.find(file);
    if (it == open_.end() || !buffer) return 0;
    auto& st = it->second;
    const size_t avail = (st.pos < st.size) ? (st.size - st.pos) : 0;
    const size_t n = std::min(size, avail);
    if (n > 0) {
        std::memcpy(buffer, st.data + st.pos, n);
        st.pos += n;
    }
    return n;
}

bool RmlEmbeddedFiles::Seek(Rml::FileHandle file, long offset, int origin) {
    auto it = open_.find(file);
    if (it == open_.end()) return false;
    auto& st = it->second;
    int64_t next = 0;
    if (origin == SEEK_SET) next = offset;
    else if (origin == SEEK_CUR) next = int64_t(st.pos) + offset;
    else if (origin == SEEK_END) next = int64_t(st.size) + offset;
    else return false;
    if (next < 0 || next > int64_t(st.size)) return false;
    st.pos = size_t(next);
    return true;
}

size_t RmlEmbeddedFiles::Tell(Rml::FileHandle file) {
    auto it = open_.find(file);
    return it != open_.end() ? it->second.pos : 0;
}

size_t RmlEmbeddedFiles::Length(Rml::FileHandle file) {
    auto it = open_.find(file);
    return it != open_.end() ? it->second.size : 0;
}

bool RmlGpuRenderer::init(SDL_GPUDevice* device, SDL_GPUTextureFormat targetFormat) {
    device_ = device;
    SDL_GPUShader* vs = derivean::render::loadEmbeddedShader(device_, {"shader/ui/RmlUi.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 0, 1});
    SDL_GPUShader* fs = derivean::render::loadEmbeddedShader(device_, {"shader/ui/RmlUi.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 0, 1});
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(device_, vs);
        if (fs) SDL_ReleaseGPUShader(device_, fs);
        return false;
    }

    SDL_GPUVertexBufferDescription vbDesc{};
    vbDesc.slot = 0;
    vbDesc.pitch = sizeof(Rml::Vertex);
    vbDesc.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute attrs[3]{};
    attrs[0].location = 0;
    attrs[0].buffer_slot = 0;
    attrs[0].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2;
    attrs[0].offset = uint32_t(offsetof(Rml::Vertex, position));

    attrs[1].location = 1;
    attrs[1].buffer_slot = 0;
    attrs[1].format = SDL_GPU_VERTEXELEMENTFORMAT_UBYTE4_NORM;
    attrs[1].offset = uint32_t(offsetof(Rml::Vertex, colour));

    attrs[2].location = 2;
    attrs[2].buffer_slot = 0;
    attrs[2].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2;
    attrs[2].offset = uint32_t(offsetof(Rml::Vertex, tex_coord));

    SDL_GPUColorTargetDescription target{};
    target.format = targetFormat;
    target.blend_state.enable_blend = true;
    // RmlUi 6.3 outputs premultiplied RGBA vertices and glyph atlas textures.
    target.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    target.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    target.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    target.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    target.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    target.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo info{};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.vertex_input_state.vertex_buffer_descriptions = &vbDesc;
    info.vertex_input_state.num_vertex_buffers = 1;
    info.vertex_input_state.vertex_attributes = attrs;
    info.vertex_input_state.num_vertex_attributes = 3;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.target_info.color_target_descriptions = &target;
    info.target_info.num_color_targets = 1;
    info.target_info.has_depth_stencil_target = false;

    pipeline_ = SDL_CreateGPUGraphicsPipeline(device_, &info);
    SDL_ReleaseGPUShader(device_, vs);
    SDL_ReleaseGPUShader(device_, fs);
    if (!pipeline_) {
        std::fprintf(stderr, "[rmlui] Failed to create SDL_GPU UI pipeline: %s\n", SDL_GetError());
        return false;
    }

    SDL_GPUSamplerCreateInfo sinfo{};
    sinfo.min_filter = SDL_GPU_FILTER_LINEAR;
    sinfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    sinfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sinfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sinfo.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler_ = SDL_CreateGPUSampler(device_, &sinfo);

    const uint8_t white[4] = {255, 255, 255, 255};
    whiteTex_ = derivean::render::createTextureRgba8(device_, white, 1, 1, false);
    return pipeline_ && sampler_ && whiteTex_;
}

void RmlGpuRenderer::destroy() {
    if (!device_) return;
    SDL_WaitForGPUIdle(device_);
    for (auto& [id, g] : geoms_) {
        if (g.vbo) SDL_ReleaseGPUBuffer(device_, g.vbo);
        if (g.ibo) SDL_ReleaseGPUBuffer(device_, g.ibo);
    }
    geoms_.clear();
    for (auto& [id, t] : textures_) {
        if (t) SDL_ReleaseGPUTexture(device_, t);
    }
    textures_.clear();
    if (whiteTex_) { SDL_ReleaseGPUTexture(device_, whiteTex_); whiteTex_ = nullptr; }
    if (sampler_) { SDL_ReleaseGPUSampler(device_, sampler_); sampler_ = nullptr; }
    if (pipeline_) { SDL_ReleaseGPUGraphicsPipeline(device_, pipeline_); pipeline_ = nullptr; }
    device_ = nullptr;
}

void RmlGpuRenderer::beginFrame(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, uint32_t width, uint32_t height) {
    activeCmd_ = cmd;
    activePass_ = pass;
    viewW_ = std::max(width, 1u);
    viewH_ = std::max(height, 1u);
    proj_ = glm::orthoRH_ZO(0.0f, float(viewW_), float(viewH_), 0.0f, -1.0f, 1.0f);
    scissorEnabled_ = false;
    scissorRect_ = {0, 0, int(viewW_), int(viewH_)};

    SDL_BindGPUGraphicsPipeline(activePass_, pipeline_);
    SDL_SetGPUScissor(activePass_, &scissorRect_);
}

void RmlGpuRenderer::endFrame() {
    activeCmd_ = nullptr;
    activePass_ = nullptr;
}

Rml::CompiledGeometryHandle RmlGpuRenderer::CompileGeometry(Rml::Span<const Rml::Vertex> vertices, Rml::Span<const int> indices) {
    if (!device_ || vertices.empty() || indices.empty()) return 0;
    GpuGeometry g{};
    g.vbo = derivean::render::createBufferWithData(device_, SDL_GPU_BUFFERUSAGE_VERTEX,
                                                   vertices.data(), uint32_t(vertices.size() * sizeof(Rml::Vertex)));
    g.ibo = derivean::render::createBufferWithData(device_, SDL_GPU_BUFFERUSAGE_INDEX,
                                                   indices.data(), uint32_t(indices.size() * sizeof(int)));
    g.indexCount = uint32_t(indices.size());
    if (!g.vbo || !g.ibo) {
        if (g.vbo) SDL_ReleaseGPUBuffer(device_, g.vbo);
        if (g.ibo) SDL_ReleaseGPUBuffer(device_, g.ibo);
        return 0;
    }
    const Rml::CompiledGeometryHandle id = nextGeomId_++;
    geoms_[id] = g;
    return id;
}

void RmlGpuRenderer::RenderGeometry(Rml::CompiledGeometryHandle geometry, Rml::Vector2f translation, Rml::TextureHandle texture) {
    if (!activeCmd_ || !activePass_) return;
    auto it = geoms_.find(geometry);
    if (it == geoms_.end()) return;
    const GpuGeometry& g = it->second;

    SDL_GPUTexture* tex = whiteTex_;
    float hasTex = 0.0f;
    if (texture != 0) {
        if (auto tit = textures_.find(texture); tit != textures_.end() && tit->second) {
            tex = tit->second;
            hasTex = 1.0f;
        }
    }

    UiVertUniforms vu{};
    vu.proj = proj_;
    vu.translateAndFlags = glm::vec4(translation.x, translation.y, hasTex, 0.0f);
    UiFragUniforms fu{glm::vec4(hasTex, 0.0f, 0.0f, 0.0f)};

    SDL_PushGPUVertexUniformData(activeCmd_, 0, &vu, sizeof(vu));
    SDL_PushGPUFragmentUniformData(activeCmd_, 0, &fu, sizeof(fu));

    SDL_GPUTextureSamplerBinding bind{tex, sampler_};
    SDL_BindGPUFragmentSamplers(activePass_, 0, &bind, 1);

    SDL_GPUBufferBinding vbind{g.vbo, 0};
    SDL_BindGPUVertexBuffers(activePass_, 0, &vbind, 1);
    SDL_GPUBufferBinding ibind{g.ibo, 0};
    SDL_BindGPUIndexBuffer(activePass_, &ibind, SDL_GPU_INDEXELEMENTSIZE_32BIT);
    SDL_DrawGPUIndexedPrimitives(activePass_, g.indexCount, 1, 0, 0, 0);
}

void RmlGpuRenderer::ReleaseGeometry(Rml::CompiledGeometryHandle geometry) {
    auto it = geoms_.find(geometry);
    if (it == geoms_.end()) return;
    if (device_) {
        if (it->second.vbo) SDL_ReleaseGPUBuffer(device_, it->second.vbo);
        if (it->second.ibo) SDL_ReleaseGPUBuffer(device_, it->second.ibo);
    }
    geoms_.erase(it);
}

Rml::TextureHandle RmlGpuRenderer::LoadTexture(Rml::Vector2i&, const Rml::String&) {
    return 0;
}

Rml::TextureHandle RmlGpuRenderer::GenerateTexture(Rml::Span<const Rml::byte> source, Rml::Vector2i dims) {
    if (!device_ || dims.x <= 0 || dims.y <= 0) return 0;
    SDL_GPUTexture* tex = derivean::render::createTextureRgba8(device_, source.data(), uint32_t(dims.x), uint32_t(dims.y), false);
    if (!tex) return 0;
    const Rml::TextureHandle id = nextTexId_++;
    textures_[id] = tex;
    return id;
}

void RmlGpuRenderer::ReleaseTexture(Rml::TextureHandle texture) {
    auto it = textures_.find(texture);
    if (it == textures_.end()) return;
    if (device_ && it->second) SDL_ReleaseGPUTexture(device_, it->second);
    textures_.erase(it);
}

void RmlGpuRenderer::EnableScissorRegion(bool enable) {
    scissorEnabled_ = enable;
    if (!activePass_) return;
    if (!enable) {
        SDL_Rect full{0, 0, int(viewW_), int(viewH_)};
        SDL_SetGPUScissor(activePass_, &full);
    } else {
        SDL_SetGPUScissor(activePass_, &scissorRect_);
    }
}

void RmlGpuRenderer::SetScissorRegion(Rml::Rectanglei region) {
    const int x = std::clamp(region.Left(), 0, int(viewW_));
    const int y = std::clamp(region.Top(), 0, int(viewH_));
    const int r = std::clamp(region.Right(), x, int(viewW_));
    const int b = std::clamp(region.Bottom(), y, int(viewH_));
    scissorRect_ = {x, y, std::max(0, r - x), std::max(0, b - y)};
    if (activePass_ && scissorEnabled_) {
        SDL_SetGPUScissor(activePass_, &scissorRect_);
    }
}

} // namespace derivean::app
