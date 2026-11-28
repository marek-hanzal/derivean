import type { Frame } from "../../../contract/GameBridge";

// Authoritative streaming readiness snapshot derived directly from the live Frame (DREV-032):
// avoids 3x 256x256 legacy chart queries that always reported {1, 1, 1} even before chunks/cubes arrived.
export function dataLevels(frame: Frame) {
  const chunksReady = frame.streamingReady && frame.visibleChunks > 0 && frame.pending.chunks === 0;
  const farReady = frame.ready.far && frame.pending.patches === 0;
  return {
    site: chunksReady ? 1 : 0,
    local: (chunksReady && frame.voxelBox !== null) ? 1 : 0,
    region: farReady ? 1 : 0,
    streamingReady: frame.streamingReady,
    visibleChunks: frame.visibleChunks,
    pendingChunks: frame.pending.chunks,
    pendingPatches: frame.pending.patches,
  };
}
