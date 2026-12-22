import { MicrocosmStaleError } from "./client.js";

const DEFAULT_BRUSH = Object.freeze({ width: 10, height: 10, delta: 0.05 });
const CLICK_DRAG_THRESHOLD_PX = 4;

const normalizeMode = (mode) => mode === "edit" || mode === "edit-genome" ? mode : "explore";

const normalizeBrushSpan = (value, fallback) => { const parsed = Math.round(Number(value)); if (!Number.isFinite(parsed)) return fallback; return Math.max(1, parsed); };

const normalizeBrushDelta = (value, fallback) => { const parsed = Number(value); return Number.isFinite(parsed) ? parsed : fallback; };

const sameTile = (a, b) => Boolean(a && b && a.x === b.x && a.y === b.y);

const tileInfoFrom = (part, tile) => part.error === undefined ? part.value : { kind: "tile-error", x: tile.x, y: tile.y, error: part.error };

const cellInfoFrom = (part, cellId) => part.error === undefined ? part.value : { kind: "cell-error", cell_id: cellId, error: part.error };

const isEditableShortcutTarget = (target) => {
    if (!(target instanceof Element)) return false;
    const tag = target.tagName.toLowerCase();
    return tag === "input" || tag === "select" || tag === "textarea" || target.isContentEditable;
};

export class MicrocosmInteraction {
    static create(options = {}) {
        const interaction = new MicrocosmInteraction(options);
        if (options.attach !== false) interaction.attach();
        return interaction;
    }

    constructor(options = {}) {
        if (!options.client) throw new Error("MicrocosmInteraction requires a MicrocosmClient.");
        if (!options.renderer) throw new Error("MicrocosmInteraction requires a MicrocosmRenderer.");
        this.client = options.client;
        this.renderer = options.renderer;
        this.canvas = options.canvas || options.renderer.canvas;
        this.onChange = options.onChange || null;
        this.onHover = options.onHover || null;
        this.onMutation = options.onMutation || null;
        this.onError = options.onError || null;
        this.genomePatch = options.genomePatch || null;
        this.mode = normalizeMode(options.mode || "explore");
        this.brush = { ...DEFAULT_BRUSH, ...(options.brush || {}) };
        this.hoverTile = null;
        this.hoverTileInfo = null;
        this.selectedTile = null;
        this.selectedTileInfo = null;
        this.selectedCellId = null;
        this.selectedCellInfo = null;
        this.selectedLineageId = null;
        this.stroke = null;
        this.pendingLeftClick = null;
        this.attached = false;
        this._listeners = [];
        this._selection = null;
        this._hoverRequestOpen = false;
        this._refreshOpen = false;
        this.syncRendererState();
    }

    get isPainting() { return this.stroke !== null; }

    get state() {
        return {
            mode: this.mode,
            brush: { ...this.brush },
            hoverTile: this.hoverTile ? { ...this.hoverTile } : null,
            hoverTileInfo: this.hoverTileInfo,
            selectedTile: this.selectedTile ? { ...this.selectedTile } : null,
            selectedTileInfo: this.selectedTileInfo,
            selectedCellId: this.selectedCellId,
            selectedCellInfo: this.selectedCellInfo,
            selectedLineageId: this.selectedLineageId,
            isPainting: this.isPainting
        };
    }

    attach() {
        if (this.attached) return;
        this.addListener(this.canvas, "pointermove", (event) => this.handlePointerMove(event));
        this.addListener(this.canvas, "pointerdown", (event) => this.handlePointerDown(event));
        this.addListener(window, "pointerup", (event) => this.handlePointerUp(event));
        this.addListener(this.canvas, "pointerleave", () => this.handlePointerLeave());
        this.addListener(this.canvas, "contextmenu", (event) => this.handleContextMenu(event));
        this.addListener(window, "keydown", (event) => this.handleKeyDown(event));
        this.attached = true;
    }

    detach() {
        for (const entry of this._listeners) entry.target.removeEventListener(entry.type, entry.listener, entry.options);
        this._listeners = [];
        this.attached = false;
        this.stroke = null;
        this.pendingLeftClick = null;
    }

    destroy() {
        this.detach();
        this.renderer.setInteractionState({ hoverTile: null, brushPreview: null });
    }

    addListener(target, type, listener, options) {
        target.addEventListener(type, listener, options);
        this._listeners.push({ target, type, listener, options });
    }

    setMode(mode) {
        this.mode = normalizeMode(mode);
        this.stroke = null;
        this.pendingLeftClick = null;
        this.syncRendererState();
        this.notifyChange();
    }

    setBrushOptions(options = {}) {
        this.brush = {
            width: normalizeBrushSpan(options.width ?? this.brush.width, this.brush.width),
            height: normalizeBrushSpan(options.height ?? this.brush.height, this.brush.height),
            delta: normalizeBrushDelta(options.delta ?? this.brush.delta, this.brush.delta)
        };
        this.syncRendererState();
        this.notifyChange();
    }

    resetWorld() {
        this.stroke = null;
        this.hoverTileInfo = null;
        this.clearSelection();
    }

    clearSelection() {
        this._selection = null;
        this.selectedTile = null;
        this.selectedTileInfo = null;
        this.selectedCellId = null;
        this.selectedCellInfo = null;
        this.selectedLineageId = null;
        this.pendingLeftClick = null;
        this.syncRendererState();
        this.notifyChange();
    }

    clearLineageSelection() {
        if (this._selection) this._selection.withLineage = false;
        this.selectedLineageId = null;
        this.syncRendererState();
        this.notifyChange();
    }

    selectLineage(lineageId) {
        if (this._selection) this._selection.withLineage = false;
        const parsed = Number(lineageId);
        this.selectedLineageId = Number.isFinite(parsed) ? (parsed >>> 0) : null;
        this.syncRendererState();
        this.notifyChange();
    }

    async refreshSelection() {
        if (!this.client.ready || this._refreshOpen) return;
        const { hoverTile, selectedTile, selectedCellId } = this;
        if (!hoverTile && !selectedTile && selectedCellId === null) return;
        this._refreshOpen = true;
        try {
            const info = await this.client.call("inspectSelection", { hoverTile, selectedTile, selectedCellId });
            if (hoverTile && sameTile(hoverTile, this.hoverTile)) this.hoverTileInfo = tileInfoFrom(info.hoverTile, hoverTile);
            if (selectedTile && sameTile(selectedTile, this.selectedTile)) this.selectedTileInfo = tileInfoFrom(info.selectedTile, selectedTile);
            if (selectedCellId !== null && selectedCellId === this.selectedCellId) {
                this.selectedCellInfo = info.selectedCell.value ?? null;
                if (this.selectedCellInfo === null) this.selectedCellId = null;
            }
            this.syncRendererState();
            if (selectedTile || selectedCellId !== null) this.notifyChange();
            else this.notifyHover();
        } catch (error) { this.reportError(error); }
        finally { this._refreshOpen = false; }
    }

    async requestHoverInfo() {
        if (!this.client.ready || !this.hoverTile || this._hoverRequestOpen) return;
        const tile = this.hoverTile;
        this._hoverRequestOpen = true;
        try {
            const info = await this.client.call("inspectTile", tile);
            if (sameTile(tile, this.hoverTile)) { this.hoverTileInfo = info; this.notifyHover(); }
        } catch (error) { this.reportError(error); }
        finally { this._hoverRequestOpen = false; }
        if (this.hoverTile && !sameTile(tile, this.hoverTile) && this.wantsHoverInfo) this.requestHoverInfo();
    }

    get wantsHoverInfo() { return !this.pendingLeftClick || !this.pendingLeftClick.moved; }

    reportError(error) {
        if (error instanceof MicrocosmStaleError) return;
        if (this.onError) this.onError(error);
        else console.error(error);
    }

    tileFromEvent(event) {
        return this.renderer.tileFromClient(event.clientX, event.clientY);
    }

    positionFromEvent(event) {
        return this.renderer.simulationFromClient(event.clientX, event.clientY);
    }

    handlePointerMove(event) {
        this.updatePendingLeftClick(event);
        const tile = this.tileFromEvent(event);
        if (!sameTile(tile, this.hoverTile) && (tile || this.hoverTile)) {
            this.hoverTile = tile ? { x: tile.x, y: tile.y } : null;
            if (!this.hoverTile || !this.wantsHoverInfo) this.hoverTileInfo = null;
            else this.requestHoverInfo();
            this.syncRendererState();
            this.notifyHover();
        } else if (this.hoverTile && !this.hoverTileInfo && this.wantsHoverInfo) this.requestHoverInfo();
        if ((this.mode === "edit" || this.mode === "edit-genome") && this.isPainting) this.applyBrush(tile, event);
    }

    handlePointerDown(event) {
        const tile = this.tileFromEvent(event);
        if (event.button === 0) {
            this.pendingLeftClick = this.mode === "explore" ? {
                pointerId: event.pointerId,
                startClientX: event.clientX,
                startClientY: event.clientY,
                startTile: tile ? { x: tile.x, y: tile.y } : null,
                startPosition: this.positionFromEvent(event),
                moved: false
            } : null;
            return;
        }
        if ((this.mode === "edit" || this.mode === "edit-genome") && event.button === 2) {
            event.preventDefault();
            this.pendingLeftClick = null;
            this.stroke = { pointerId: event.pointerId, lastPaintKey: null, failed: false };
            try { this.canvas.setPointerCapture(event.pointerId); } catch { /* ignore */ }
            this.applyBrush(tile, event);
            return;
        }
        if (event.button === 2) {
            event.preventDefault();
            this.pendingLeftClick = null;
            this.selectLineageFromTile(tile, this.positionFromEvent(event));
        }
    }

    handlePointerUp(event) {
        if (event.button === 0) { this.finishPendingLeftClick(event); return; }
        if (event.button === 2) {
            this.stroke = null;
            try { this.canvas.releasePointerCapture(event.pointerId); } catch { /* ignore */ }
            this.syncRendererState();
            this.notifyChange();
        }
    }

    handlePointerLeave() {
        this.hoverTile = null;
        this.hoverTileInfo = null;
        if (!this.isPainting) this.renderer.setInteractionState({ hoverTile: null, brushPreview: null });
        this.notifyHover();
    }

    handleContextMenu(event) {
        event.preventDefault();
    }

    handleKeyDown(event) {
        if (isEditableShortcutTarget(event.target)) return;
        if (event.key === "Escape") { event.preventDefault(); this.clearSelection(); return; }
        if (event.key.toLowerCase() === "e") { event.preventDefault(); this.setMode(this.mode === "explore" ? "edit" : "explore"); }
    }

    updatePendingLeftClick(event) {
        const pending = this.pendingLeftClick;
        if (!pending || event.pointerId !== pending.pointerId) return;
        const dx = event.clientX - pending.startClientX;
        const dy = event.clientY - pending.startClientY;
        if ((dx * dx + dy * dy) > CLICK_DRAG_THRESHOLD_PX * CLICK_DRAG_THRESHOLD_PX) pending.moved = true;
    }

    finishPendingLeftClick(event) {
        const pending = this.pendingLeftClick;
        if (!pending || event.pointerId !== pending.pointerId) return;
        this.updatePendingLeftClick(event);
        this.pendingLeftClick = null;
        if (pending.moved || this.mode !== "explore") return;
        const tile = this.tileFromEvent(event) || pending.startTile;
        const position = this.positionFromEvent(event) || pending.startPosition;
        this.selectTile(tile, position);
    }

    async selectTile(tile, position = null, withLineage = false) {
        if (!tile || !this.client.ready) return;
        const selection = { withLineage };
        this._selection = selection;
        this.selectedTile = { x: tile.x, y: tile.y };
        this.selectedCellId = null;
        this.selectedCellInfo = null;
        this.syncRendererState();
        this.notifyChange();
        try {
            const answer = await this.client.call("selectAt", { x: tile.x, y: tile.y }, position && { x: position.x, y: position.y });
            if (this._selection !== selection) return;
            this.selectedTileInfo = tileInfoFrom(answer.tile, tile);
            this.selectedCellId = answer.cellId;
            this.selectedCellInfo = answer.cell && cellInfoFrom(answer.cell, answer.cellId);
            if (selection.withLineage) {
                const lineageId = this.selectedCellInfo ? this.selectedCellInfo.lineage_id : null;
                this.selectedLineageId = lineageId == null ? null : Number(lineageId) >>> 0;
            }
            this.syncRendererState();
            this.notifyChange();
        } catch (error) { this.reportError(error); }
    }

    selectLineageFromTile(tile, position = null) {
        if (!tile) { this.clearLineageSelection(); return; }
        this.selectTile(tile, position, true);
    }

    applyBrush(tile, event) {
        if (!tile || !this.client.ready) return;
        const stroke = this.stroke;
        const key = `${this.mode}:${tile.x},${tile.y}`;
        if (key === stroke.lastPaintKey) return;
        stroke.lastPaintKey = key;
        event.preventDefault();
        this.hoverTile = { x: tile.x, y: tile.y };
        this.syncRendererState();
        this.notifyHover();
        this.sendDab(stroke, this.hoverTile);
    }

    async sendDab(stroke, tile) {
        const brush = { ...this.brush };
        try {
            let mutation = null;
            if (this.mode === "edit-genome") {
                const patch = typeof this.genomePatch === "function" ? this.genomePatch() : null;
                if (!patch) throw new Error("Genome brush requires a genome patch draft.");
                const result = await this.client.call("applyGenomeBrush", tile.x, tile.y, brush.width, brush.height, patch);
                mutation = { type: "genome-brush", tile, brush, result };
            } else {
                await this.client.call("applyEnvalBrush", tile.x, tile.y, brush.width, brush.height, brush.delta);
                mutation = { type: "enval-brush", tile, brush };
            }
            this.requestHoverInfo();
            if (this.onMutation) this.onMutation(mutation);
        } catch (error) {
            if (stroke.failed) return;
            stroke.failed = true;
            if (this.stroke === stroke) {
                this.stroke = null;
                try { this.canvas.releasePointerCapture(stroke.pointerId); } catch { /* ignore */ }
            }
            this.reportError(error);
        }
    }

    syncRendererState() {
        const brushPreview = (this.mode === "edit" || this.mode === "edit-genome") && this.hoverTile ? {
            x: this.hoverTile.x, y: this.hoverTile.y,
            width: this.brush.width, height: this.brush.height
        } : null;
        this.renderer.setInteractionState({
            selectedLineageId: this.selectedLineageId,
            selectedCellId: this.selectedCellId,
            selectedTile: this.selectedTile,
            hoverTile: this.hoverTile,
            brushPreview
        });
    }

    notifyHover() {
        if (this.onHover) this.onHover();
    }

    notifyChange() {
        if (this.onChange) this.onChange(this.state);
    }
}
