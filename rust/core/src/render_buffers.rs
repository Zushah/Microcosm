#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[repr(u32)]
pub enum RenderDisplayMode {
    #[default]
    Enval = 0,
    Occupancy = 1,
    TotalElements = 2,
    ElementA = 3,
    ElementB = 4,
    ElementC = 5,
    ElementD = 6,
    ElementE = 7,
    ElementF = 8,
}

impl RenderDisplayMode {
    pub fn from_u32(value: u32) -> Option<Self> {
        Some(match value {
            0 => Self::Enval,
            1 => Self::Occupancy,
            2 => Self::TotalElements,
            3 => Self::ElementA,
            4 => Self::ElementB,
            5 => Self::ElementC,
            6 => Self::ElementD,
            7 => Self::ElementE,
            8 => Self::ElementF,
            _ => return None,
        })
    }

    pub(crate) fn element_index(self) -> Option<usize> {
        match self {
            Self::ElementA => Some(0),
            Self::ElementB => Some(1),
            Self::ElementC => Some(2),
            Self::ElementD => Some(3),
            Self::ElementE => Some(4),
            Self::ElementF => Some(5),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RenderVisualState {
    pub display_mode: RenderDisplayMode,
    pub selected_lineage: Option<u32>,
    pub selected_cell: Option<u32>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct RenderBuffers {
    pub width: u32,
    pub height: u32,
    pub tick_count: u64,
    pub sim_time_seconds: f64,
    pub render_epoch: u32,

    /// The selected display view's raw value per tile, in tile-index order `x * height + y`.
    pub tile_field: Vec<f32>,

    pub cell_id: Vec<u32>,
    /// Packed glyph positions in scene space: `[x, y, z, _]`.
    pub cell_point_data: Vec<f32>,
    /// Packed identity quaternions: `[qx, qy, qz, qw]`.
    pub cell_rotation_data: Vec<f32>,
    /// Packed ellipsoid scales in world units: `[rx, ry, rz, _]`.
    pub cell_scale_data: Vec<f32>,
    /// Packed linear RGBA colors aligned with `cell_point_data`.
    pub cell_rgba: Vec<f32>,
    pub cell_radius: Vec<f32>,
    pub cell_energy: Vec<f32>,
    pub cell_lineage: Vec<u32>,
    pub cell_flags: Vec<u32>,
    pub cell_enzyme_count: Vec<u32>,
    pub cell_generation: Vec<u32>,
    pub cell_age_seconds: Vec<f32>,
}

impl RenderBuffers {
    pub fn tile_count(&self) -> usize {
        self.tile_field.len()
    }

    pub fn cell_count(&self) -> usize {
        self.cell_id.len()
    }

    pub fn clear(&mut self) {
        self.width = 0;
        self.height = 0;
        self.tick_count = 0;
        self.sim_time_seconds = 0.0;
        self.render_epoch = 0;
        self.tile_field.clear();
        self.cell_id.clear();
        self.cell_point_data.clear();
        self.cell_rotation_data.clear();
        self.cell_scale_data.clear();
        self.cell_rgba.clear();
        self.cell_radius.clear();
        self.cell_energy.clear();
        self.cell_lineage.clear();
        self.cell_flags.clear();
        self.cell_enzyme_count.clear();
        self.cell_generation.clear();
        self.cell_age_seconds.clear();
    }

    pub fn refresh_cell_rgba(&mut self, visual: &RenderVisualState) {
        self.cell_rgba.clear();
        self.cell_rgba.reserve(self.cell_count().saturating_mul(4));
        debug_assert_eq!(self.cell_lineage.len(), self.cell_count());
        for cell_index in 0..self.cell_count() {
            let id = self.cell_id[cell_index];
            let lineage = self.cell_lineage[cell_index];
            let cell_color = if visual.selected_cell == Some(id) {
                [1.0, 0.93, 0.30]
            } else {
                lineage_rgb01(lineage)
            };
            let alpha = if visual.selected_cell == Some(id)
                || visual.selected_lineage.is_none()
                || visual.selected_lineage == Some(lineage)
            {
                1.0
            } else {
                0.20
            };
            self.cell_rgba.extend_from_slice(&[
                srgb_to_linear(cell_color[0]),
                srgb_to_linear(cell_color[1]),
                srgb_to_linear(cell_color[2]),
                alpha,
            ]);
        }
    }
}

fn lineage_rgb01(lineage_id: u32) -> [f32; 3] {
    let mut value = lineage_id ^ 0x9e37_79b9;
    value = (value ^ (value >> 16)).wrapping_mul(0x85eb_ca6b);
    value = (value ^ (value >> 13)).wrapping_mul(0xc2b2_ae35);
    value ^= value >> 16;
    hsl_to_rgb01((value % 360) as f64, 0.70, 0.55)
}

fn hsl_to_rgb01(hue_degrees: f64, saturation: f64, lightness: f64) -> [f32; 3] {
    let hue = hue_degrees.rem_euclid(360.0);
    let saturation = saturation.clamp(0.0, 1.0);
    let lightness = lightness.clamp(0.0, 1.0);
    let chroma = (1.0 - (2.0 * lightness - 1.0).abs()) * saturation;
    let hue_prime = hue / 60.0;
    let x = chroma * (1.0 - (hue_prime.rem_euclid(2.0) - 1.0).abs());
    let (r1, g1, b1) = match hue_prime as u32 {
        0 => (chroma, x, 0.0),
        1 => (x, chroma, 0.0),
        2 => (0.0, chroma, x),
        3 => (0.0, x, chroma),
        4 => (x, 0.0, chroma),
        _ => (chroma, 0.0, x),
    };
    let m = lightness - chroma * 0.5;
    [
        ((r1 + m) * 255.0).round().clamp(0.0, 255.0) as f32 / 255.0,
        ((g1 + m) * 255.0).round().clamp(0.0, 255.0) as f32 / 255.0,
        ((b1 + m) * 255.0).round().clamp(0.0, 255.0) as f32 / 255.0,
    ]
}

fn srgb_to_linear(value: f32) -> f32 {
    if value <= 0.04045 {
        value / 12.92
    } else {
        ((value + 0.055) / 1.055).powf(2.4)
    }
}
