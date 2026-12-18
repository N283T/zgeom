# zgeom — distances, angles, dihedrals and backbone torsions from PDB/mmCIF (ZBioKit member; PyMOL as oracle)

Kept as a validated reference implementation and library; it is not being extended.

## Checks

- `zig fmt --check build.zig build.zig.zon src` and `zig build test --summary all` (what CI runs natively on Linux, macOS and Windows).
- CI also cross-compiles `zig build -Dtarget=<t> -Doptimize=ReleaseFast` for `{x86_64,aarch64}-{linux,macos,windows}`.
- Opt-in oracle: `zig build oracle-test` compares all 1CRN phi/psi/omega with PyMOL 3.x (0.001° tolerance). It needs `pymol` on `PATH` (e.g. `PATH=/Applications/PyMOL.app/Contents/bin:$PATH`). Pass = exit code 0; PyMOL runs with `-q`, so no success line is printed (FlexNet license warnings in the output do not mean failure).

## Reference & data

- Test data: `$HOME/pdb` (read-only; never modify). `$HOME/pdb/afdb` structures are clean inputs for smoke tests; use experimental entries for altlocs, insertion codes, missing atoms, multiple models and ligands.
- Keep small redistributable fixtures in `tests/fixtures`.
- Use already-installed or project-local tools as oracles; no global installs.

## Invariants

- Scientific definitions, units, selection, altloc, model and exit-status rules are in `README.md` and `docs/design-mvp.md`; keep code and docs in sync.

## Do not

- Import sibling ZBioKit repositories (under `$HOME/ghq/github.com/N283T`) as libraries for convenience code; copy small pieces with attribution instead. The only considered exception is MD file I/O via `ztraj`, kept narrow and explicit.
