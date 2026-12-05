// Cohesive RmlUi 6.3 SystemInterface (SDL3), FileInterface (embedded binary), and batched SDL_GPU RenderInterface (456 lines).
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

inline uint32_t alignUp(uint32_t v, uint32_t alignment) {
    return (v + alignment - 1u) & ~(alignment - 1u);
}

inline uint32_t align16(uint32_t v) {
    return alignUp(v, 16u);
}

inline uint32_t align512(uint32_t v) {
    return alignUp(v, 512u);
}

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
    for (auto* b : deferredReleaseBufs_) SDL_ReleaseGPUBuffer(device_, b);
    deferredReleaseBufs_.clear();
    for (auto* b : prevReleaseBufs_) SDL_ReleaseGPUBuffer(device_, b);
    prevReleaseBufs_.clear();
    for (auto* t : deferredReleaseTexs_) SDL_ReleaseGPUTexture(device_, t);
    deferredReleaseTexs_.clear();
    for (auto* t : prevReleaseTexs_) SDL_ReleaseGPUTexture(device_, t);
    prevReleaseTexs_.clear();
    pendingBufUploads_.clear();
    pendingBufBytes_.clear();
    pendingTexUploads_.clear();
    pendingTexBytes_.clear();
    frameDraws_.clear();
    if (uploadStaging_) { SDL_ReleaseGPUTransferBuffer(device_, uploadStaging_); uploadStaging_ = nullptr; }
    uploadStagingCap_ = 0;
    if (whiteTex_) { SDL_ReleaseGPUTexture(device_, whiteTex_); whiteTex_ = nullptr; }
    if (sampler_) { SDL_ReleaseGPUSampler(device_, sampler_); sampler_ = nullptr; }
    if (pipeline_) { SDL_ReleaseGPUGraphicsPipeline(device_, pipeline_); pipeline_ = nullptr; }
    device_ = nullptr;
}

void RmlGpuRenderer::beginRecord(uint32_t width, uint32_t height) {
    viewW_ = std::max(width, 1u);
    viewH_ = std::max(height, 1u);
    proj_ = glm::orthoRH_ZO(0.0f, float(viewW_), float(viewH_), 0.0f, -1.0f, 1.0f);
    scissorEnabled_ = false;
    scissorRect_ = {0, 0, int(viewW_), int(viewH_)};
    frameDraws_.clear();
}

void RmlGpuRenderer::flushAndDraw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain) {
    if (!device_ || !cmd || !swapchain) return;

    // 1. Batch all pending CompileGeometry & GenerateTexture uploads into ONE pre-pass copy pass on `cmd`.
    // Align texture staging offsets to 512 B (D3D12 SDL_GPUTextureTransferInfo safe) and preserve pending
    // upload queues on staging allocation/map failure instead of silently drawing empty resources.
    bool uploadsReady = true;
    if (!pendingBufUploads_.empty() || !pendingTexUploads_.empty()) {
        const uint32_t bufBytes = pendingTexUploads_.empty()
            ? align16(uint32_t(pendingBufBytes_.size()))
            : align512(uint32_t(pendingBufBytes_.size()));
        const uint32_t texBytes = uint32_t(pendingTexBytes_.size());
        const uint32_t totalBytes = bufBytes + texBytes;
        if (totalBytes > 0) {
            uploadsReady = false;
            if (!uploadStaging_ || uploadStagingCap_ < totalBytes) {
                const uint32_t allocBytes = std::max<uint32_t>({totalBytes, uploadStagingCap_ * 2u, 256u * 1024u});
                SDL_GPUTransferBufferCreateInfo tbinfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocBytes, 0};
                if (SDL_GPUTransferBuffer* nextStaging = SDL_CreateGPUTransferBuffer(device_, &tbinfo)) {
                    if (uploadStaging_) SDL_ReleaseGPUTransferBuffer(device_, uploadStaging_);
                    uploadStaging_ = nextStaging;
                    uploadStagingCap_ = allocBytes;
                }
            }
            if (uploadStaging_ && uploadStagingCap_ >= totalBytes) {
                if (auto* dst = static_cast<uint8_t*>(SDL_MapGPUTransferBuffer(device_, uploadStaging_, true))) {
                    if (!pendingBufBytes_.empty()) {
                        std::memcpy(dst, pendingBufBytes_.data(), pendingBufBytes_.size());
                    }
                    if (!pendingTexBytes_.empty()) {
                        std::memcpy(dst + bufBytes, pendingTexBytes_.data(), pendingTexBytes_.size());
                    }
                    SDL_UnmapGPUTransferBuffer(device_, uploadStaging_);

                    if (SDL_GPUCopyPass* copy = SDL_BeginGPUCopyPass(cmd)) {
                        for (const auto& u : pendingBufUploads_) {
                            SDL_GPUTransferBufferLocation src{uploadStaging_, u.srcOffset};
                            SDL_GPUBufferRegion region{u.dst, 0, u.size};
                            SDL_UploadToGPUBuffer(copy, &src, &region, false);
                        }
                        for (const auto& t : pendingTexUploads_) {
                            SDL_GPUTextureTransferInfo src{};
                            src.transfer_buffer = uploadStaging_;
                            src.offset = bufBytes + t.srcOffset;
                            src.pixels_per_row = t.width;
                            src.rows_per_layer = t.height;
                            SDL_GPUTextureRegion region{};
                            region.texture = t.dst;
                            region.w = t.width;
                            region.h = t.height;
                            region.d = 1;
                            SDL_UploadToGPUTexture(copy, &src, &region, false);
                        }
                        SDL_EndGPUCopyPass(copy);
                        uploadsReady = true;
                    }
                }
            }
        }
        if (uploadsReady) {
            pendingBufUploads_.clear();
            pendingBufBytes_.clear();
            pendingTexUploads_.clear();
            pendingTexBytes_.clear();
        }
    }

    // 2. Replay all recorded UI draw calls inside a single render pass (skip if staging uploads failed).
    if (uploadsReady && !frameDraws_.empty()) {
        SDL_GPUColorTargetInfo target{};
        target.texture = swapchain;
        target.load_op = SDL_GPU_LOADOP_LOAD;
        target.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
        SDL_BindGPUGraphicsPipeline(pass, pipeline_);

        SDL_Rect activeScissor{-1, -1, -1, -1};
        SDL_GPUTexture* activeTex = nullptr;

        for (const auto& d : frameDraws_) {
            if (d.scissor.w <= 0 || d.scissor.h <= 0) continue;
            if (d.scissor.x != activeScissor.x || d.scissor.y != activeScissor.y ||
                d.scissor.w != activeScissor.w || d.scissor.h != activeScissor.h) {
                activeScissor = d.scissor;
                SDL_SetGPUScissor(pass, &activeScissor);
            }
            if (d.tex != activeTex) {
                activeTex = d.tex;
                SDL_GPUTextureSamplerBinding bind{activeTex, sampler_};
                SDL_BindGPUFragmentSamplers(pass, 0, &bind, 1);
            }

            UiVertUniforms vu{};
            vu.proj = proj_;
            vu.translateAndFlags = glm::vec4(d.tx, d.ty, d.hasTex, 0.0f);
            UiFragUniforms fu{glm::vec4(d.hasTex, 0.0f, 0.0f, 0.0f)};
            SDL_PushGPUVertexUniformData(cmd, 0, &vu, sizeof(vu));
            SDL_PushGPUFragmentUniformData(cmd, 0, &fu, sizeof(fu));

            SDL_GPUBufferBinding vbind{d.vbo, 0};
            SDL_BindGPUVertexBuffers(pass, 0, &vbind, 1);
            SDL_GPUBufferBinding ibind{d.ibo, 0};
            SDL_BindGPUIndexBuffer(pass, &ibind, SDL_GPU_INDEXELEMENTSIZE_32BIT);
            SDL_DrawGPUIndexedPrimitives(pass, d.indexCount, 1, 0, 0, 0);
        }
        SDL_EndGPURenderPass(pass);
    }

    // 3. Release resources retired on the previous frame (safely past `cmd` submission) and stage this frame's releases.
    // Keep deferred releases queued while pending uploads remain unsubmitted so retried upload targets stay valid.
    for (auto* b : prevReleaseBufs_) SDL_ReleaseGPUBuffer(device_, b);
    prevReleaseBufs_.clear();
    for (auto* t : prevReleaseTexs_) SDL_ReleaseGPUTexture(device_, t);
    prevReleaseTexs_.clear();
    if (uploadsReady) {
        prevReleaseBufs_.swap(deferredReleaseBufs_);
        prevReleaseTexs_.swap(deferredReleaseTexs_);
    }
}

Rml::CompiledGeometryHandle RmlGpuRenderer::CompileGeometry(Rml::Span<const Rml::Vertex> vertices, Rml::Span<const int> indices) {
    if (!device_ || vertices.empty() || indices.empty()) return 0;
    const uint32_t vbBytes = uint32_t(vertices.size() * sizeof(Rml::Vertex));
    const uint32_t ibBytes = uint32_t(indices.size() * sizeof(int));

    SDL_GPUBufferCreateInfo vinfo{};
    vinfo.usage = SDL_GPU_BUFFERUSAGE_VERTEX;
    vinfo.size = vbBytes;
    SDL_GPUBuffer* vbo = SDL_CreateGPUBuffer(device_, &vinfo);

    SDL_GPUBufferCreateInfo iinfo{};
    iinfo.usage = SDL_GPU_BUFFERUSAGE_INDEX;
    iinfo.size = ibBytes;
    SDL_GPUBuffer* ibo = SDL_CreateGPUBuffer(device_, &iinfo);

    if (!vbo || !ibo) {
        if (vbo) SDL_ReleaseGPUBuffer(device_, vbo);
        if (ibo) SDL_ReleaseGPUBuffer(device_, ibo);
        return 0;
    }

    const uint32_t vbOff = align16(uint32_t(pendingBufBytes_.size()));
    const uint32_t ibOff = align16(vbOff + vbBytes);
    pendingBufBytes_.resize(size_t(ibOff) + ibBytes);
    std::memcpy(pendingBufBytes_.data() + vbOff, vertices.data(), vbBytes);
    std::memcpy(pendingBufBytes_.data() + ibOff, indices.data(), ibBytes);
    pendingBufUploads_.push_back({vbo, vbOff, vbBytes});
    pendingBufUploads_.push_back({ibo, ibOff, ibBytes});

    const Rml::CompiledGeometryHandle id = nextGeomId_++;
    geoms_[id] = {vbo, ibo, uint32_t(indices.size())};
    return id;
}

void RmlGpuRenderer::RenderGeometry(Rml::CompiledGeometryHandle geometry, Rml::Vector2f translation, Rml::TextureHandle texture) {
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
    const SDL_Rect scissor = scissorEnabled_ ? scissorRect_ : SDL_Rect{0, 0, int(viewW_), int(viewH_)};
    frameDraws_.push_back({g.vbo, g.ibo, g.indexCount, tex, hasTex, translation.x, translation.y, scissor});
}

void RmlGpuRenderer::ReleaseGeometry(Rml::CompiledGeometryHandle geometry) {
    auto it = geoms_.find(geometry);
    if (it == geoms_.end()) return;
    if (device_) {
        if (it->second.vbo) deferredReleaseBufs_.push_back(it->second.vbo);
        if (it->second.ibo) deferredReleaseBufs_.push_back(it->second.ibo);
    }
    geoms_.erase(it);
}

Rml::TextureHandle RmlGpuRenderer::LoadTexture(Rml::Vector2i&, const Rml::String&) {
    return 0;
}

Rml::TextureHandle RmlGpuRenderer::GenerateTexture(Rml::Span<const Rml::byte> source, Rml::Vector2i dims) {
    if (!device_ || dims.x <= 0 || dims.y <= 0) return 0;
    const uint32_t w = uint32_t(dims.x);
    const uint32_t h = uint32_t(dims.y);
    const uint32_t byteSize = w * h * 4u;
    if (source.size() < byteSize) return 0;

    SDL_GPUTextureCreateInfo tinfo{};
    tinfo.type = SDL_GPU_TEXTURETYPE_2D;
    tinfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    tinfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    tinfo.width = w;
    tinfo.height = h;
    tinfo.layer_count_or_depth = 1;
    tinfo.num_levels = 1;
    tinfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTexture* tex = SDL_CreateGPUTexture(device_, &tinfo);
    if (!tex) return 0;

    const uint32_t off = align512(uint32_t(pendingTexBytes_.size()));
    pendingTexBytes_.resize(size_t(off) + byteSize);
    std::memcpy(pendingTexBytes_.data() + off, source.data(), byteSize);
    pendingTexUploads_.push_back({tex, off, w, h});

    const Rml::TextureHandle id = nextTexId_++;
    textures_[id] = tex;
    return id;
}

void RmlGpuRenderer::ReleaseTexture(Rml::TextureHandle texture) {
    auto it = textures_.find(texture);
    if (it == textures_.end()) return;
    if (device_ && it->second) deferredReleaseTexs_.push_back(it->second);
    textures_.erase(it);
}

void RmlGpuRenderer::EnableScissorRegion(bool enable) {
    scissorEnabled_ = enable;
}

void RmlGpuRenderer::SetScissorRegion(Rml::Rectanglei region) {
    const int x = std::clamp(region.Left(), 0, int(viewW_));
    const int y = std::clamp(region.Top(), 0, int(viewH_));
    const int r = std::clamp(region.Right(), x, int(viewW_));
    const int b = std::clamp(region.Bottom(), y, int(viewH_));
    scissorRect_ = {x, y, std::max(0, r - x), std::max(0, b - y)};
}

} // namespace derivean::app
