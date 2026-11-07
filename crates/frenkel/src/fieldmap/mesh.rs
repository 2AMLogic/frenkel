//! The lattice-aligned tetrahedral mesh of the field map, as a reusable
//! builder for the N-conductor solve ([`super::multi_electrode`]).
//!
//! The mesh is the one `docs/design/m3-fields.md` decision (c) fixes and
//! [`super::field_map`] builds inline: each lattice cell is `refine^3` equal
//! hexahedra, each split into the six tetrahedra of [`super::AXIS_ORDERS`]
//! (Kuhn split), with the same node numbering `i + (fx + 1) (j + (fy + 1) k)`.
//! Only the dielectric cells receive tetrahedra; a conductor cell's nodes
//! are pinned by the caller. This is the same block, not a second design:
//! the split table is shared, and moving `field_map` onto this builder is a
//! follow-up (#166) kept out of this change so that it does not collide with
//! parallel edits of `fieldmap.rs`.

use geode_core::mesh::TetMesh;

use super::{FieldMapError, AXIS_ORDERS};
use crate::lattice::Lattice;

/// A tetrahedral mesh of the dielectric cells of a lattice.
pub(crate) struct LatticeMesh {
    /// The mesh handed to `geode-fem`.
    pub(crate) mesh: TetMesh,
    /// Relative permittivity of each tetrahedron.
    pub(crate) eps_tet: Vec<f64>,
    /// Index of the first tetrahedron of each cell, `None` for a conductor
    /// cell. A cell's tetrahedra are contiguous.
    pub(crate) cell_start: Vec<Option<usize>>,
    /// Tetrahedra per cell, `6 refine^3`.
    pub(crate) per_cell: usize,
    /// Fine-grid sizes `(nx m, ny m, nz m)` and the refinement `m`.
    fine: (usize, usize, usize),
    m: usize,
    nx: usize,
    ny: usize,
}

/// Rejects a zero refinement and a mesh beyond the solver's `u32` indices.
pub(crate) fn check_size(lattice: &Lattice, refine: u32) -> Result<(), FieldMapError> {
    if refine == 0 {
        return Err(FieldMapError::ZeroRefine);
    }
    let (nx, ny, nz) = lattice.dims();
    let m = u64::from(refine);
    let nodes = (u64::from(nx) * m + 1) * (u64::from(ny) * m + 1) * (u64::from(nz) * m + 1);
    let tets = 6 * u64::from(nx) * u64::from(ny) * u64::from(nz) * m * m * m;
    if nodes > u64::from(u32::MAX) || tets > u64::from(u32::MAX) {
        return Err(FieldMapError::TooLarge);
    }
    Ok(())
}

impl LatticeMesh {
    /// Builds the mesh. `eps_r` holds one value per layer; `dielectric`
    /// says whether a cell (lattice index) is meshed. The caller has run
    /// [`check_size`].
    pub(crate) fn build(
        lattice: &Lattice,
        refine: u32,
        eps_r: &[f64],
        dielectric: impl Fn(u32) -> bool,
    ) -> Self {
        let (nx, ny, nz) = lattice.dims();
        let (nx, ny, nz) = (nx as usize, ny as usize, nz as usize);
        let m = refine as usize;
        let h = lattice.a0().value() / m as f64;
        let (fx, fy, fz) = (nx * m, ny * m, nz * m);
        let mut out = Self {
            mesh: TetMesh {
                nodes: Vec::with_capacity((fx + 1) * (fy + 1) * (fz + 1)),
                tets: Vec::new(),
                physical_groups: std::collections::BTreeMap::new(),
            },
            eps_tet: Vec::new(),
            cell_start: vec![None; nx * ny * nz],
            per_cell: 6 * m * m * m,
            fine: (fx, fy, fz),
            m,
            nx,
            ny,
        };
        for k in 0..=fz {
            for j in 0..=fy {
                for i in 0..=fx {
                    out.mesh
                        .nodes
                        .push([i as f64 * h, j as f64 * h, k as f64 * h]);
                }
            }
        }
        for (z, &eps_layer) in eps_r.iter().enumerate().take(nz) {
            for y in 0..ny {
                for x in 0..nx {
                    let cell = x + nx * (y + ny * z);
                    // Within u32: the lattice indexes cells with u32.
                    #[allow(clippy::cast_possible_truncation)]
                    if !dielectric(cell as u32) {
                        continue;
                    }
                    out.cell_start[cell] = Some(out.mesh.tets.len());
                    for sk in 0..m {
                        for sj in 0..m {
                            for si in 0..m {
                                let o = [x * m + si, y * m + sj, z * m + sk];
                                for order in AXIS_ORDERS {
                                    let mut c = o;
                                    let mut tet = [out.node(c[0], c[1], c[2]); 4];
                                    for (n, axis) in order.iter().enumerate() {
                                        c[*axis] += 1;
                                        tet[n + 1] = out.node(c[0], c[1], c[2]);
                                    }
                                    out.mesh.tets.push(tet);
                                    out.eps_tet.push(eps_layer);
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// Node index of fine-grid point `(i, j, k)`.
    pub(crate) fn node(&self, i: usize, j: usize, k: usize) -> u32 {
        let (fx, fy, _) = self.fine;
        // Within u32 by `check_size`.
        #[allow(clippy::cast_possible_truncation)]
        let n = (i + (fx + 1) * (j + (fy + 1) * k)) as u32;
        n
    }

    /// Every node of the closed cell `cell` (lattice index), `(m + 1)^3` of
    /// them.
    pub(crate) fn cell_nodes(&self, cell: u32) -> Vec<u32> {
        let cell = cell as usize;
        let (x, rest) = (cell % self.nx, cell / self.nx);
        let (y, z) = (rest % self.ny, rest / self.ny);
        let m = self.m;
        let mut out = Vec::with_capacity((m + 1).pow(3));
        for k in z * m..=(z + 1) * m {
            for j in y * m..=(y + 1) * m {
                for i in x * m..=(x + 1) * m {
                    out.push(self.node(i, j, k));
                }
            }
        }
        out
    }

    /// Every node of the horizontal plane `k` of the fine grid (`0` is the
    /// top face of layer 0, `nz m` the bottom face of the last layer).
    pub(crate) fn plane_nodes(&self, k: usize) -> Vec<u32> {
        let (fx, fy, _) = self.fine;
        let mut out = Vec::with_capacity((fx + 1) * (fy + 1));
        for j in 0..=fy {
            for i in 0..=fx {
                out.push(self.node(i, j, k));
            }
        }
        out
    }

    /// The index of the bottom plane, `nz m`.
    pub(crate) const fn bottom_plane(&self) -> usize {
        self.fine.2
    }

    /// Cell means of `|E|` over the per-tetrahedron fields `e`, and the
    /// largest single-tetrahedron `|E|` (as in [`super::field_map`]).
    pub(crate) fn cell_means(&self, e: &[[f64; 3]]) -> (Vec<Option<f64>>, f64) {
        let magnitude = |v: &[f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let max_tet_field = e.iter().map(magnitude).fold(0.0, f64::max);
        let fields = self
            .cell_start
            .iter()
            .map(|start| {
                start.map(|s| {
                    let sum: f64 = e[s..s + self.per_cell].iter().map(magnitude).sum();
                    sum / self.per_cell as f64
                })
            })
            .collect();
        (fields, max_tet_field)
    }
}
