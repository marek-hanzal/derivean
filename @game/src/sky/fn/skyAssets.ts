import { ClampToEdgeWrapping, LinearFilter, RepeatWrapping, SRGBColorSpace, Texture } from "three/webgpu";
import milkyWayUrl from "../asset/milkyway.webp";
import moonUrl from "../asset/moon.jpg";

// Loads a bundled image asset (WebP/JPEG) into a standard Three.js Texture (never a DataTexture, so WebGPU always uploads
// the decoded HTMLImageElement via copyExternalImageToTexture rather than writeTexture).
function loadTexture(url: string): { texture: Texture; ready: Promise<HTMLImageElement | null> } {
  const tex = new Texture();
  tex.colorSpace = SRGBColorSpace;
  tex.wrapS = RepeatWrapping;
  tex.wrapT = ClampToEdgeWrapping;
  tex.minFilter = LinearFilter;
  tex.magFilter = LinearFilter;
  tex.generateMipmaps = false;

  if (typeof Image === "undefined") {
    return { texture: tex, ready: Promise.resolve(null) };
  }

  const ready = new Promise<HTMLImageElement | null>((resolve) => {
    const img = new Image();
    img.onload = () => {
      tex.image = img;
      tex.needsUpdate = true;
      resolve(img);
    };
    img.onerror = () => resolve(null);
    img.src = url;
  });
  return { texture: tex, ready };
}

let cachedMilkyWay: { texture: Texture; ready: Promise<HTMLImageElement | null> } | undefined;
let cachedMoon: { texture: Texture; ready: Promise<HTMLImageElement | null> } | undefined;

export function getMilkyWayTexture() {
  if (!cachedMilkyWay) cachedMilkyWay = loadTexture(milkyWayUrl);
  return cachedMilkyWay;
}

export function getMoonTexture() {
  if (!cachedMoon) cachedMoon = loadTexture(moonUrl);
  return cachedMoon;
}
