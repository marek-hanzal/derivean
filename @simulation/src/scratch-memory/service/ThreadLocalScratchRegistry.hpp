#pragma once

#include <utility>

namespace derivean::simulation::scratchMemory {

struct ThreadLocalScratchNode final {
    void* storagePointer = nullptr;
    void (*releaseCallback)(void*) noexcept = nullptr;
    ThreadLocalScratchNode* previousNode = nullptr;
    ThreadLocalScratchNode* nextNode = nullptr;
};

namespace detail {

void registerCurrentThreadScratchNode(ThreadLocalScratchNode& node) noexcept;
void unregisterCurrentThreadScratchNode(ThreadLocalScratchNode& node) noexcept;
void registerProcessScratchReleaseCallback(void (*releaseCallback)() noexcept) noexcept;

} // namespace detail

// Releases all registered thread_local simulation scratch buffers and caches owned by the calling thread.
void releaseCurrentThreadScratchMemory() noexcept;

// Owns a thread_local simulation scratch workspace or cache and registers it in the calling thread's intrusive list
// so releaseCurrentThreadScratchMemory() frees all retained heap allocations with zero locks or destruction-order UB.
template <typename WorkspaceType> class ManagedThreadLocalScratch final {
  public:
    ManagedThreadLocalScratch() noexcept {
        node_.storagePointer = &workspace_;
        node_.releaseCallback = &releaseWorkspace;
        detail::registerCurrentThreadScratchNode(node_);
    }

    ~ManagedThreadLocalScratch() noexcept {
        detail::unregisterCurrentThreadScratchNode(node_);
    }

    ManagedThreadLocalScratch(const ManagedThreadLocalScratch&) = delete;
    ManagedThreadLocalScratch& operator=(const ManagedThreadLocalScratch&) = delete;
    ManagedThreadLocalScratch(ManagedThreadLocalScratch&&) = delete;
    ManagedThreadLocalScratch& operator=(ManagedThreadLocalScratch&&) = delete;

    [[nodiscard]] WorkspaceType& get() noexcept {
        return workspace_;
    }

    [[nodiscard]] const WorkspaceType& get() const noexcept {
        return workspace_;
    }

    void release() noexcept {
        releaseWorkspace(&workspace_);
    }

  private:
    static void releaseWorkspace(void* rawStorage) noexcept {
        auto* typedWorkspace = static_cast<WorkspaceType*>(rawStorage);
        WorkspaceType emptyWorkspace{};
        using std::swap;
        swap(*typedWorkspace, emptyWorkspace);
    }

    WorkspaceType workspace_{};
    ThreadLocalScratchNode node_{};
};

} // namespace derivean::simulation::scratchMemory
