const MEMORY_EXPORT = "memory";

const REQUIRED_MICROCOSM_EXPORTS = Object.freeze([
    MEMORY_EXPORT,
    "microcosm_version_ptr",
    "microcosm_version_len",
    "microcosm_abi_version_ptr",
    "microcosm_abi_version_len",
    "microcosm_stats_size",
    "microcosm_last_error_ptr",
    "microcosm_last_error_len",
    "microcosm_alloc",
    "microcosm_free",
    "microcosm_create",
    "microcosm_destroy",
    "microcosm_reset",
    "microcosm_step_no_stats",
    "microcosm_refresh_render_buffers",
    "microcosm_refresh_stats",
    "microcosm_set_render_view",
    "microcosm_stats_ptr",
    "microcosm_tile_count",
    "microcosm_cell_count",
    "microcosm_render_epoch",
    "microcosm_query_result_ptr",
    "microcosm_query_result_len",
    "microcosm_inspect_tile",
    "microcosm_inspect_cell",
    "microcosm_pick_cell",
    "microcosm_inspect_cell_detail",
    "microcosm_inspect_cell_elements",
    "microcosm_inspect_cell_fluxes",
    "microcosm_inspect_lineage",
    "microcosm_list_lineages",
    "microcosm_apply_cell_genome_patch",
    "microcosm_apply_genome_brush",
    "microcosm_set_tile_enval",
    "microcosm_adjust_tile_enval",
    "microcosm_brush_enval_rect",
    "microcosm_tile_field_ptr",
    "microcosm_cell_point_data_ptr",
    "microcosm_cell_point_data_len",
    "microcosm_cell_scale_data_ptr",
    "microcosm_cell_scale_data_len",
    "microcosm_cell_rgba_ptr",
    "microcosm_cell_rgba_len",
    "microcosm_cell_radius_ptr",
    "microcosm_cell_energy_ptr",
    "microcosm_cell_enzyme_count_ptr",
    "microcosm_cell_generation_ptr",
    "microcosm_cell_age_seconds_ptr"
]);

const describeUrl = (url) => url instanceof URL ? url.href : String(url);

const loadMicrocosmWasm = async (wasmUrl) => {
    const response = await fetch(wasmUrl);
    if (!response.ok) throw new Error(`Failed to fetch Microcosm WebAssembly from ${describeUrl(wasmUrl)} (${response.status} ${response.statusText}).`);
    const contentType = response.headers.get("content-type") || "";
    if (WebAssembly.instantiateStreaming && contentType.includes("application/wasm")) {
        try { return await WebAssembly.instantiateStreaming(response); }
        catch (error) { throw new Error(`Failed to instantiate Microcosm WebAssembly stream: ${error.message}`); }
    }
    const bytes = await response.arrayBuffer();
    try { return await WebAssembly.instantiate(bytes); }
    catch (error) { throw new Error(`Failed to instantiate Microcosm WebAssembly bytes: ${error.message}`); }
};

const assertMicrocosmExports = (exportsObject) => {
    const missing = [];
    for (const name of REQUIRED_MICROCOSM_EXPORTS) if (!Object.prototype.hasOwnProperty.call(exportsObject, name)) missing.push(name);
    if (missing.length > 0) throw new Error(`Microcosm WebAssembly is missing required export(s): ${missing.join(", ")}. The checked-in ./rust/microcosm.wasm is likely stale; rebuild it with python scripts/build.py.`);
};

export const createMicrocosmBridge = async (options = {}) => {
    const wasmUrl = options.wasmUrl || new URL("../rust/microcosm.wasm", import.meta.url);
    const { instance } = await loadMicrocosmWasm(wasmUrl);
    const exportsObject = instance.exports;
    assertMicrocosmExports(exportsObject);
    const memory = exportsObject[MEMORY_EXPORT];
    const decoder = new TextDecoder();
    return {
        memory,
        getFunction: (name) => {
            const value = exportsObject[name];
            if (typeof value !== "function") throw new Error(`Microcosm WebAssembly export ${name} is not a function.`);
            return value;
        },
        readUtf8: (ptr, length) => decoder.decode(new Uint8Array(memory.buffer, ptr, length)),
        dataView: (ptr, byteLength) => new DataView(memory.buffer, ptr, byteLength)
    };
};
