import { FramebufferTexture, HalfFloatType, LinearFilter, type Material, type Node, type Texture, ViewportTextureNode } from "three/webgpu";
import { screenUV } from "three/tsl";

// The opaque HDR scene colour behind a transparent water pixel, snapshotted once before the material draws
// so water can sample refracted underwater seabed/rocks via Snell's Law without extra scene passes.
// Tracks and disposes all per-target clones created by Three's `ViewportTextureNode.getTextureForReference`.
export function bedColor(material: Material, uvNode: Node<"vec2"> = screenUV) {
  const sceneColor = new FramebufferTexture(1, 1);
  sceneColor.type = HalfFloatType;
  sceneColor.minFilter = LinearFilter;
  sceneColor.magFilter = LinearFilter;
  sceneColor.generateMipmaps = false;

  const node = new ViewportTextureNode(uvNode, null, sceneColor);
  node.generateMipmaps = false;
  const copies = new Set<Texture>([sceneColor]);
  const copyFor = node.getTextureForReference.bind(node);
  node.getTextureForReference = (reference) => {
    const copy = copyFor(reference);
    copies.add(copy);
    return copy;
  };
  material.addEventListener("dispose", () => {
    for (const copy of copies) copy.dispose();
    copies.clear();
  });
  return node;
}
