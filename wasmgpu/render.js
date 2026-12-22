import { TILE_VIEWS, TILE_VIEW_KEYS, HIGHLIGHTS, buildTileColorTable } from "./colors.js";

const TILE_VIEWS_BY_KEY = Object.freeze(Object.fromEntries(TILE_VIEWS.map((view) => [view.key, view])));

const CELL_RECORD_BYTES = 16;
const INITIAL_CELL_CAPACITY = 1024;

const sameTile = (a, b) => a === b || Boolean(a && b && a.x === b.x && a.y === b.y);

const sameBrush = (a, b) => a === b || Boolean(a && b && a.x === b.x && a.y === b.y && a.width === b.width && a.height === b.height);

const wrapIndex = (value, size) => ((value % size) + size) % size;

export const MICROCOSM_DISPLAY_MODES = TILE_VIEW_KEYS;

export class MicrocosmRenderer {
    static async create(options = {}) {
        const WasmGPU = options.WasmGPU;
        if (!WasmGPU || typeof WasmGPU.create !== "function") throw new Error("MicrocosmRenderer requires a WasmGPU object with WasmGPU.create(...).");
        const canvas = options.canvas || document.getElementById("wasmgpuCanvas");
        if (!(canvas instanceof HTMLCanvasElement)) throw new Error("MicrocosmRenderer requires a canvas element.");
        const wgpu = await WasmGPU.create(canvas, {
            antialias: false,
            powerPreference: "high-performance",
            frustumCulling: false,
            occlusionCulling: false,
            ...(options.descriptor || {})
        });
        const renderer = new MicrocosmRenderer(wgpu, canvas, options);
        renderer.initializeScene();
        return renderer;
    }

    constructor(wgpu, canvas, options = {}) {
        this._wgpu = wgpu;
        this._canvas = canvas;
        this._scene = null;
        this._camera = null;
        this._controls = null;
        this._lattice = null;
        this._tileBuffer = null;
        this._colormaps = null;
        this._highlights = [];
        this._cells = null;
        this._cellBuffers = null;
        this._cellCapacity = 0;
        this._displayMode = TILE_VIEW_KEYS.includes(options.displayMode) ? options.displayMode : "enval";
        this._drawnMode = null;
        this._selectedLineage = null;
        this._selectedTile = null;
        this._selectedCellId = null;
        this._hoverTile = null;
        this._brushPreview = null;
        this._pausedVisualState = false;
        this._viewDirty = true;
        this._highlightsDirty = true;
        this._width = 0;
        this._height = 0;
        this._tileCount = 0;
        this._cellCount = 0;
        this._lastCanvasWidth = 0;
        this._lastCanvasHeight = 0;
        this._viewInitialized = false;
        this._frameCount = 0;
        this._destroyed = false;
    }

    get wgpu() { return this._wgpu; }
    get scene() { return this._scene; }
    get camera() { return this._camera; }
    get canvas() { return this._canvas; }
    get displayMode() { return this._displayMode; }
    get width() { return this._width; }
    get height() { return this._height; }
    get hasWorld() { return this._lattice !== null; }
    get tileCountRendered() { return this._tileCount; }
    get cellCountRendered() { return this._cellCount; }
    get frameCount() { return this._frameCount; }

    get diagnostics() {
        return {
            displayMode: this._drawnMode,
            tileCountRendered: this._tileCount,
            cellCountRendered: this._cellCount,
            frameCount: this._frameCount,
            world: this._width > 0 && this._height > 0 ? `${this._width} × ${this._height}` : "—",
            zoom: this._controls ? this._controls.zoom : 1,
            cameraCenter: this.cameraCenterLabel(),
            selectedLineage: this._selectedLineage,
            selectedCellId: this._selectedCellId,
            selectedTile: this._selectedTile
        };
    }

    initializeScene() {
        this._scene = this._wgpu.createScene([0.965, 0.965, 0.965]);
        this._camera = this._wgpu.createCamera.orthographic({ near: 0.01, far: 5000 });
        this._camera.transform.setPosition(0, 0, 1000);
        this._camera.lookAt(0, 0, 0);
        this._controls = this._wgpu.createControls.orbit(this._camera, this._canvas, {
            enableRotate: false,
            enablePan: true,
            enableZoom: true,
            zoomOnCursor: true,
            enableDamping: false,
            minZoom: 1,
            maxZoom: 75,
            mouseButtons: { pan: 0, zoom: 1, rotate: -1 }
        });
        this._colormaps = Object.freeze(Object.fromEntries(TILE_VIEWS.map((view) => [
            view.key,
            this._wgpu.color.map.fromPalette(buildTileColorTable(view), { filter: "linear", colorSpace: "srgb" })
        ])));
    }

    setDisplayMode(mode) {
        if (!TILE_VIEW_KEYS.includes(mode)) throw new Error(`Unsupported Microcosm display mode: ${mode}`);
        if (mode === this._displayMode) return;
        this._displayMode = mode;
        this._viewDirty = true;
    }

    setSelectedLineage(lineageId) {
        const next = lineageId == null ? null : Number(lineageId) >>> 0;
        if (next === this._selectedLineage) return;
        this._selectedLineage = next;
        this._viewDirty = true;
    }

    setSelectedTile(tile) {
        const next = tile ? { x: Number(tile.x) | 0, y: Number(tile.y) | 0 } : null;
        if (sameTile(next, this._selectedTile)) return;
        this._selectedTile = next;
        this._highlightsDirty = true;
    }

    setSelectedCell(cellId) {
        const next = cellId == null ? null : Number(cellId) >>> 0;
        if (next === this._selectedCellId) return;
        this._selectedCellId = next;
        this._viewDirty = true;
    }

    setHoverTile(tile) {
        const next = tile ? { x: Number(tile.x) | 0, y: Number(tile.y) | 0 } : null;
        if (sameTile(next, this._hoverTile)) return;
        this._hoverTile = next;
        this._highlightsDirty = true;
    }

    setBrushPreview(preview) {
        const next = preview ? {
            x: Number(preview.x) | 0,
            y: Number(preview.y) | 0,
            width: Math.max(1, Number(preview.width) | 0),
            height: Math.max(1, Number(preview.height) | 0)
        } : null;
        if (sameBrush(next, this._brushPreview)) return;
        this._brushPreview = next;
        this._highlightsDirty = true;
    }

    setInteractionState(state = {}) {
        if (Object.prototype.hasOwnProperty.call(state, "selectedLineageId")) this.setSelectedLineage(state.selectedLineageId);
        if (Object.prototype.hasOwnProperty.call(state, "selectedCellId")) this.setSelectedCell(state.selectedCellId);
        if (Object.prototype.hasOwnProperty.call(state, "selectedTile")) this.setSelectedTile(state.selectedTile);
        if (Object.prototype.hasOwnProperty.call(state, "hoverTile")) this.setHoverTile(state.hoverTile);
        if (Object.prototype.hasOwnProperty.call(state, "brushPreview")) this.setBrushPreview(state.brushPreview);
    }

    get view() {
        return {
            displayMode: this._displayMode,
            selectedLineageId: this._selectedLineage,
            selectedCellId: this._selectedCellId
        };
    }

    takeViewChange() {
        if (!this._viewDirty) return null;
        this._viewDirty = false;
        return this.view;
    }

    canvasToWorld(clientX, clientY) {
        if (!this._camera || this._width <= 0 || this._height <= 0) return null;
        const rect = this._canvas.getBoundingClientRect();
        if (rect.width <= 0 || rect.height <= 0) return null;
        const x = clientX - rect.left;
        const y = clientY - rect.top;
        if (x < 0 || y < 0 || x > rect.width || y > rect.height) return null;
        const u = x / rect.width;
        const v = y / rect.height;
        const cameraPosition = this._camera.position || [0, 0, 0];
        const projectionX = this._camera.left + u * (this._camera.right - this._camera.left);
        const projectionY = this._camera.top - v * (this._camera.top - this._camera.bottom);
        return {
            x: cameraPosition[0] + projectionX,
            y: cameraPosition[1] + projectionY,
            canvasX: x,
            canvasY: y
        };
    }

    worldToTile(worldX, worldY, options = {}) {
        if (this._width <= 0 || this._height <= 0) return null;
        let x = Math.floor(worldX + this._width * 0.5);
        let y = Math.floor(this._height * 0.5 - worldY);
        if (options.wrap) {
            x = ((x % this._width) + this._width) % this._width;
            y = ((y % this._height) + this._height) % this._height;
            return { x, y, index: this.tileIndex(x, y) };
        }
        if (x < 0 || y < 0 || x >= this._width || y >= this._height) return null;
        return { x, y, index: this.tileIndex(x, y) };
    }

    tileFromClient(clientX, clientY, options = {}) {
        const world = this.canvasToWorld(clientX, clientY);
        if (!world) return null;
        const tile = this.worldToTile(world.x, world.y, options);
        return tile ? { ...tile, worldX: world.x, worldY: world.y, canvasX: world.canvasX, canvasY: world.canvasY } : null;
    }

    simulationFromClient(clientX, clientY) {
        const world = this.canvasToWorld(clientX, clientY);
        if (!world || this._width <= 0 || this._height <= 0) return null;
        return {
            x: world.x + this._width * 0.5 - 0.5,
            y: this._height * 0.5 - world.y - 0.5,
            worldX: world.x,
            worldY: world.y,
            canvasX: world.canvasX,
            canvasY: world.canvasY
        };
    }

    tileIndex(x, y) {
        if (this._height <= 0) return -1;
        return (Number(x) | 0) * this._height + (Number(y) | 0);
    }

    setPausedVisualState(paused) { this._pausedVisualState = !!paused; }

    updateFromFrame(frame) {
        this.assertLive();
        const { width, height, tileCount, cellCount, displayMode, sections, buffer } = frame;
        if (tileCount !== width * height || sections.tiles.byteLength !== tileCount * 4) throw new Error(`A Microcosm frame for ${width} × ${height} tiles must contain ${width * height} tile values.`);
        for (const name of ["positions", "scales", "colors"]) if (sections[name].byteLength !== cellCount * CELL_RECORD_BYTES) throw new Error(`A Microcosm frame with ${cellCount} cells must contain ${cellCount} cell ${name}.`);
        const dimensionsChanged = width !== this._width || height !== this._height;
        this._width = width;
        this._height = height;
        this._tileCount = tileCount;
        this._cellCount = cellCount;
        if (!this._lattice || dimensionsChanged) {
            this.createLattice(displayMode);
            this.destroyCells();
        } else if (displayMode !== this._drawnMode) {
            const view = TILE_VIEWS_BY_KEY[displayMode];
            this._lattice.colormap = this._colormaps[view.key];
            this._lattice.setScaleTransform(view.scale);
        }
        this._drawnMode = displayMode;
        this.uploadSection(this._tileBuffer, buffer, sections.tiles);
        this._lattice.markDataDirty();
        this.reserveCells(cellCount);
        if (cellCount > 0) {
            this.uploadSection(this._cellBuffers.positions, buffer, sections.positions);
            this.uploadSection(this._cellBuffers.scales, buffer, sections.scales);
            this.uploadSection(this._cellBuffers.colors, buffer, sections.colors);
        }
        if (this._cells) this._cells.instanceCount = cellCount;
        if (dimensionsChanged || !this._viewInitialized) this.fitView({ saveState: true });
    }

    uploadSection(target, buffer, section) { this._wgpu.gpu.queue.writeBuffer(target, 0, buffer, section.byteOffset, section.byteLength); }

    createStorageBuffer(label, size) { return this._wgpu.gpu.device.createBuffer({ label, size, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST }); }

    createLattice(displayMode) {
        this.destroyLattice();
        const view = TILE_VIEWS_BY_KEY[displayMode];
        this._tileBuffer = this.createStorageBuffer("microcosm.tile-field", this._tileCount * 4);
        this._lattice = this._wgpu.createLatticeSpace({
            dimensions: [this._height, this._width],
            componentCount: 1,
            dataBuffer: this._tileBuffer,
            ownBuffers: true,
            origin: [-this._height * 0.5 + 0.5, -this._width * 0.5 + 0.5, 0],
            spacing: [1, 1, 1],
            cellScale: 1,
            colorMode: "scalar",
            colormap: this._colormaps[view.key],
            scaleTransform: view.scale,
            opacity: 1,
            lit: false,
            blendMode: "opaque",
            depthWrite: true,
            depthTest: true,
            keepCPUData: false,
            name: "microcosm.tile-field"
        });
        this._lattice.transform.setRotationFromEuler(0, 0, -Math.PI * 0.5);
        this._scene.add(this._lattice);
        this.createHighlights();
    }

    destroyLattice() {
        if (!this._lattice) return;
        this._scene?.remove?.(this._lattice);
        this._lattice.destroy();
        this._lattice = null;
        this._tileBuffer = null;
    }

    createHighlights() {
        this.destroyHighlights();
        const tileCount = this._width * this._height;
        this._highlights = HIGHLIGHTS.map((spec) => {
            const lattice = this._wgpu.createLatticeSpace({
                dimensions: [this._height, this._width],
                origin: [-this._height * 0.5 + 0.5, -this._width * 0.5 + 0.5, spec.z],
                spacing: [1, 1, 1],
                cellScale: 1,
                colorMode: "solid",
                solidColor: this._wgpu.color.srgbToLinear([...spec.color, spec.alpha]),
                mask: new Uint32Array(tileCount),
                opacity: 1,
                lit: false,
                blendMode: "transparent",
                depthWrite: false,
                depthTest: false,
                keepCPUData: true,
                visible: false,
                name: `microcosm.${spec.name}-highlight`
            });
            lattice.transform.setRotationFromEuler(0, 0, -Math.PI * 0.5);
            this._scene.add(lattice);
            return { name: spec.name, lattice, mask: new Uint32Array(tileCount), applied: undefined };
        });
        this._highlightsDirty = true;
    }

    destroyHighlights() {
        for (const layer of this._highlights) {
            this._scene?.remove?.(layer.lattice);
            layer.lattice.destroy();
        }
        this._highlights = [];
    }

    highlightState(name) {
        if (name === "brush") return this._brushPreview;
        if (name === "hover") return this._hoverTile;
        return this._selectedTile;
    }

    updateHighlights() {
        if (!this._highlightsDirty) return;
        this._highlightsDirty = false;
        for (const layer of this._highlights) {
            const state = this.highlightState(layer.name);
            if (layer.applied !== undefined && (layer.name === "brush" ? sameBrush(state, layer.applied) : sameTile(state, layer.applied))) continue;
            layer.mask.fill(0);
            const drawn = layer.name === "brush" ? this.markBrush(layer.mask, state) : this.markTile(layer.mask, state);
            layer.lattice.updateMask(layer.mask, 0);
            layer.lattice.visible = drawn;
            layer.applied = state;
        }
    }

    markTile(mask, tile) {
        if (!tile || tile.x < 0 || tile.y < 0 || tile.x >= this._width || tile.y >= this._height) return false;
        mask[this.tileIndex(tile.x, tile.y)] = 1;
        return true;
    }

    markBrush(mask, brush) {
        if (!brush) return false;
        const spanX = Math.min(Math.max(1, brush.width), this._width);
        const spanY = Math.min(Math.max(1, brush.height), this._height);
        const startX = brush.x - Math.floor(spanX / 2);
        const startY = brush.y - Math.floor(spanY / 2);
        for (let dx = 0; dx < spanX; dx++) {
            const column = wrapIndex(startX + dx, this._width) * this._height;
            for (let dy = 0; dy < spanY; dy++) mask[column + wrapIndex(startY + dy, this._height)] = 1;
        }
        return true;
    }

    reserveCells(count) {
        if (count === 0 || count <= this._cellCapacity) return;
        let capacity = this._cellCapacity || INITIAL_CELL_CAPACITY;
        while (capacity < count) capacity *= 2;
        const createBuffer = (name) => this.createStorageBuffer(`microcosm.cell-${name}`, capacity * CELL_RECORD_BYTES);
        const buffers = { positions: createBuffer("positions"), rotations: createBuffer("rotations"), scales: createBuffer("scales"), colors: createBuffer("colors") };
        const identities = new Float32Array(capacity * 4);
        for (let i = 3; i < identities.length; i += 4) identities[i] = 1;
        this._wgpu.gpu.queue.writeBuffer(buffers.rotations, 0, identities);
        if (this._cells) this._cells.setBuffers(buffers.positions, buffers.rotations, buffers.scales, buffers.colors, count, { ownBuffers: true });
        else this.createCells(buffers, count);
        this._cellBuffers = buffers;
        this._cellCapacity = capacity;
    }

    createCells(buffers, instanceCount) {
        this._cells = this._wgpu.createGlyphField({
            shape: "ellipsoid",
            positionsBuffer: buffers.positions,
            rotationsBuffer: buffers.rotations,
            scalesBuffer: buffers.scales,
            attributesBuffer: buffers.colors,
            ownBuffers: true,
            instanceCount,
            boundsMin: [-this._width * 0.5 - 1, -this._height * 0.5 - 1, 0],
            boundsMax: [this._width * 0.5 + 1, this._height * 0.5 + 1, 1],
            opacity: 1,
            colorMode: "rgba",
            lit: false,
            blendMode: "transparent",
            depthWrite: false,
            depthTest: true,
            keepCPUData: false,
            name: "microcosm.cells",
            scaleTransform: {
                componentCount: 4,
                componentIndex: 3,
                stride: 4,
                offset: 0,
                mode: "linear",
                clampMode: "none",
                domainMin: 0,
                domainMax: 1
            }
        });
        this._scene.add(this._cells);
    }

    destroyCells() {
        if (!this._cells) return;
        this._scene?.remove?.(this._cells);
        this._cells.destroy();
        this._cells = null;
        this._cellBuffers = null;
        this._cellCapacity = 0;
    }

    measureCanvas() {
        return {
            width: Math.max(1, this._canvas.clientWidth || this._canvas.width || 1),
            height: Math.max(1, this._canvas.clientHeight || this._canvas.height || 1)
        };
    }

    fittedFrustum() {
        const canvas = this.measureCanvas();
        const aspect = canvas.width / canvas.height;
        const worldAspect = this._width / this._height;
        const margin = 3;
        let halfWidth = this._width * 0.5 + margin;
        let halfHeight = this._height * 0.5 + margin;
        if (aspect > worldAspect) halfWidth = halfHeight * aspect;
        else halfHeight = halfWidth / aspect;
        return { canvas, halfWidth, halfHeight };
    }

    applyCameraView(center, zoom = 1, options = {}) {
        if (!this._camera || this._width <= 0 || this._height <= 0) return;
        const fitted = this.fittedFrustum();
        this._lastCanvasWidth = fitted.canvas.width;
        this._lastCanvasHeight = fitted.canvas.height;
        this._camera.left = -fitted.halfWidth;
        this._camera.right = fitted.halfWidth;
        this._camera.top = fitted.halfHeight;
        this._camera.bottom = -fitted.halfHeight;
        const z = Math.max(this._width, this._height, 10) * 2;
        const target = [Number(center[0]) || 0, Number(center[1]) || 0, 0];
        this._camera.transform.setPosition(target[0], target[1], z);
        this._camera.lookAt(target[0], target[1], target[2]);
        if (this._controls) {
            if (typeof this._controls.setTarget === "function") this._controls.setTarget(target);
            else this._controls.target = target;
            this._controls.syncFromCamera();
            this._controls.zoom = Math.max(1, Math.min(75, Number(zoom) || 1));
            this._controls.update(0);
            if (options.saveState) this._controls.saveState();
        }
        this._viewInitialized = true;
    }

    fitView(options = {}) { this.applyCameraView([0, 0, 0], 1, { saveState: options.saveState !== false }); }

    cameraCenter() {
        if (this._controls && Array.isArray(this._controls.target)) return this._controls.target;
        if (this._camera && this._camera.position) return [this._camera.position[0] || 0, this._camera.position[1] || 0, 0];
        return [0, 0, 0];
    }

    cameraCenterLabel() {
        const center = this.cameraCenter();
        return `${center[0].toFixed(2)}, ${center[1].toFixed(2)}`;
    }

    resize(force = false) {
        if (!this._camera || this._width <= 0 || this._height <= 0) return;
        const canvas = this.measureCanvas();
        if (!force && canvas.width === this._lastCanvasWidth && canvas.height === this._lastCanvasHeight) return;
        const center = this.cameraCenter();
        const zoom = this._controls ? this._controls.zoom : 1;
        this.applyCameraView(center, zoom, { saveState: false });
    }

    updateControls(dtSeconds = 0) { if (this._controls) this._controls.update(dtSeconds); }

    render(dtSeconds = 0) {
        this.assertLive();
        this.resize();
        this.updateControls(dtSeconds);
        this.updateHighlights();
        this._wgpu.render(this._scene, this._camera);
        this._frameCount++;
    }

    destroy() {
        if (this._destroyed) return;
        this._controls?.dispose?.();
        this._controls = null;
        this.destroyLattice();
        this.destroyHighlights();
        this.destroyCells();
        this._wgpu?.destroy?.();
        this._destroyed = true;
    }

    assertLive() { if (this._destroyed) throw new Error("MicrocosmRenderer has been destroyed."); }
}
