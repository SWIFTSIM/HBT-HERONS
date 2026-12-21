# Parameters

HBT-HERONS accepts several parameters, which tells the code about the simulation [format and file structure](#file-io), how subhaloes are [tracked and unbound](#subhaloes), the gravity [tree and softening](#gravity), the [unit system](#units) and whether the box is [cosmological](#simulation-box). There are also [miscellaneous](#miscellaneous) options provided for very specific simulation setups.

Some of these parameters are **mandatory**, which means that the code will not work if no information is provided. Other parameters are optional, either because they are not used depending on the simulation setup, or because they default to a predefined value. The default values are specified in [`src/config_parser.h`](https://github.com/SWIFTSIM/HBT-HERONS/blob/master/src/config_parser.h) and we provide them when relevant in the tables below.

!!! tip

    When adding a new simulation format, we always recommend relying on the output metadata to load important parameters e.g. the unit system, box size, gravitational softening etc. This is implemented for `Swift` simulations at the moment.

## I/O

These parameters set the format of the simulation, how the output of the simulation is saved and how many outputs to analyse.

### File paths

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `SnapshotPath`                   | - | Path to the files containing the particle information.                   |
| `HaloPath`                           | - | Path to the files containing the particle FoF group memberships. |
| `SnapshotFileBase`                           | - | Base name for the snapshot files. |
| `SnapshotDirBase`                           | - | Base name for the directories where snapshot subfiles are saved, if applicable. If there is no subdirectory,  omit this option.|
| `SubhaloPath`                           | - | Base directory where the subhalo catalogues will be saved. |
| `MinSnapshotIndex`                           | 0 | The minimum output number for the HBT-HERONS analysis. |
| `MaxSnapshotIndex`                           | - | The maximum output number for the HBT-HERONS analysis. This does not equal the number of simulation outputs if only a subset of outputs is being analysed, as indicated by `SnapshotIdList`.  |
| `SnapshotIdList`                           | - | Space-separated list indicating a subset of simulation outputs to analyse, if applicable. For example, if we only want to analyse every second snapshot of a ten snapshot run: 1 3 5 7 9. It needs one entry per snapshot index, i.e. at least `MaxSnapshotIndex` + 1 entries (`MaxSnapshotIndex` = 4 in the example). |

#### Snapshot name list

If the snapshot file names cannot be built from `SnapshotFileBase`, `SnapshotDirBase` and the snapshot number (for example EAGLE-like names that include the redshift, such as `snapshot_028_z000p000`), they can be listed in a file called `snapshotlist.txt` placed in `SubhaloPath`. HBT-HERONS reads this file automatically if it exists, so do not leave one there unless you want it to be used.

The file contains one name per line, without the file extension, in place of the name that HBT-HERONS would otherwise build. Text after a `#` is ignored. There must be exactly one line per snapshot index (`MaxSnapshotIndex` + 1 lines). It cannot be combined with `SnapshotIdList`.

### File I/O

!!! warning

    File formats that are not based on Swift outputs have not been explicitly tested using HBT-HERONS. Compatibility with
    alternative formats are there based on what was implemented at the time of forking HBT+. We do not expect the changes that HBT-HERONS makes will affect I/O significantly, but tread carefully.

These options specify the format of the simulation particle and FoF group data. It also determines whether additional information for the particles bound to a subhalo is saved.

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `SnapshotFormat`                   | `gadget` | The format used by files containing the particle information. Accepted values are `gadget`, `gadget4`, `apostle` and `swiftsim`. |
| `GroupFileFormat`                           | `gadget3_int` | The format used by the files containing the FoF memberships of particles. |
| `ParticlesSplit`                           | 1 for `swiftsim`, 0 otherwise | If particles split in the simulation, in which case their splitting history needs to be provided. Only implemented for `Swift` hydrodynamical simulations, and always 0 for other formats.|
| `SaveBoundParticleProperties`                           | 0 | If the position, velocity, mass and type of particles bound to subhaloes should be saved alongside the subhalo catalogues. It also includes thermal energy if thermal unbinding is enabled. |
| `SaveBoundParticleBindingEnergies`                           | 0 | If the internally calculated binding energies of particles bound to subhaloes should be saved alongside the subhalo catalogues. |
| `SaveBoundParticlePotentialEnergies`                           | 0 | If the internally calculated potential energies of particles bound to subhaloes should be saved alongside the subhalo catalogues. |
| `MaxConcurrentIO`                           | 10 | Maximum number of MPI ranks that read from the input files at the same time. |
| `BalanceOnUnbindingCost`                           | 1 | If FoF groups are distributed across MPI ranks so that each rank gets a similar predicted unbinding cost, rather than a similar number of particles. The cost per particle is measured, as a function of group size, while unbinding each output, and used for the next one. The first output analysed in a run is always balanced on particle number. |
| `ThreadLargeGroups`                           | 1 | If FoF groups that alone make up a large fraction of the unbinding work of a rank are unbound one at a time using all OpenMP threads of the rank, before the remaining groups are unbound concurrently. Has no effect with one thread per rank. |

## Units

The unit system used by the simulation and used in the outputs. For `Swift` outputs,
the values are set using the snapshot metadata.

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:590px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `MassInMsunh`                   | 1e10 | Mass of particles in units of $\mathrm{M}_{\odot}\,h^{-1}$.                   |
| `LengthInMpch`                           | 1 | Lengths in units of $\mathrm{Mpc}\,h^{-1}$. |
| `VelInKmS`                           | 1| Velocity in units of $\mathrm{km}\,\mathrm{s}^{-1}$. |

## Simulation box

If the box is periodic, and if so, the box size.

<!-- | <div style="width:275px">Property</div> | <div style="width:787px">Description</div>       | -->
| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:590px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `PeriodicBoundaryOn`                    | `1` | Whether the box is periodic.                   |
| `BoxSize`                               | - | Side length of each side of the box. Only cubes are supported. |

## Gravity

### Tree

These options specify how the tree is built and the geometric condition used to open a tree node.

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `TreeNodeOpenAngle`                   | 0.45 | Geometric criterion used to determine whether a tree node should be opened or can be used as is. Smaller values make the code slower but more accurate.             |
| `TreeAllocFactor`                           | 0.8 | The maximum number of cells used in the gravity tree, relative to the number of particles. |
| `TreeMinNumOfCells`                           | 10 | Minimum number of tree cells to use. |

### Softening

The value of the softening used for the gravity kernel. Should always be provided, unless the I/O can load it directly from the particle output metadata (e.g. `Swift`).

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `SofteningHalo`                   | - | The comoving gravitational softening value in units of `LengthInMpch`. Assumed to be the same for all particle types.                   |
| `MaxPhysicalSofteningHalo`                           | - | The maximum physical gravitational softening value in units of `LengthInMpch`. If no value is provided, the gravitational softening length will always be based on `SofteningHalo`. Assumed to be the same for all particle types. |

## Subhaloes

Various options that tell the code how to do the unbinding, the subhalo self-boundness conditions and the tracking of subhaloes. Since the choices the user makes here will affect to some degree the properties and tracking of subhaloes, we show [here](../algorithm/parameter_choices.md) how subhalo-related summary statistics change with the choice of parameters.

### Unbinding

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `BoundMassPrecision`                                | 0.995 | Convergence threshold for the iterative unbinding: it stops once the ratio of the number of bound particles between two consecutive unbinding iterations is at least this value. Must be in the range (0, 1]. |
| `SourceSubRelaxFactor`                              | 3 | How many particles a subhalo can have associated to it, relative to its number of bound particles. |
| `MaxSampleSizeOfPotentialEstimate`                  | 1000 | Maximum number of particles used to estimate the gravitational potential of particles. If the subhalo has more particles than this value, a randomly selected `MaxSampleSizeOfPotentialEstimate` particles are used as gravity sources. To disable subsampling, set its value equal to 0.|
| `DoNotSubsampleParticleTypes`                  | 5 | Particle types that will never be subsampled, even if the subhalo is sufficiently large to trigger subsampling. Provide the value(s) as a space-separated list of particle type numbers|
| `PotentialEstimateUpscaleMassesPerType`                  | 1 | Boolean controlling whether the mass upscale factor to ensure mass conservation during particle subsampling is the same for all particles types (0) or it is done on a per-particle-type basis (1). |
| `RefineMostBoundParticle`                           | 1 | If the self-binding energy of the most bound subset of particles should be computed after unbinding the subhalo. This step is done to better identify the most bound particle if potential subsampling was enabled. |
| `BoundFractionCenterRefinement`                     | 0.1 | Fraction of the most bound particles whose self-binding energies are computed to better estimate the most bound particle. The actual value is `max(MaxSampleSizeOfPotentialEstimate, BoundFractionCenterRefinement)` |

### Sinking

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `SubCoreSizeMin`                                | 20 | The minimum number of most bound particles used to calculate the phase-space coordinates and dispersion associated with the core of resolved subhaloes.                   |
| `SubCoreSizeFactor`                              | 0.0 | The fraction of most bound particles used to calculate the phase-space coordinates and dispersion associated with the core of resolved subhaloes. If this value is less than `SubCoreSizeMin`, it is the value specified in `SubCoreSizeMin` that it is used. |
| `MergeTrappedSubhalos`                  | 1 |  Boolean indicating whether to manually merge self-bound subhaloes that overlap in phase-space. Recommended to always leave on to prevent overlapping subhaloes. |
| `MergerCriterionSymmetric`              | 1 |  Boolean indicating whether the phase-space overlap test is symmetric, i.e. two subhaloes merge if either lies within the core dispersion of the other. If 0, only the core dispersion of the subhalo higher in the hierarchy is used, which was the behaviour of earlier versions. Set to 0 only for consistency with runs made with earlier versions. |

### Tracking

Parameters relating to the tracking and merging of subhaloes, as well as the criteria used to determine if a subhalo is self-bound or not.

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `TracerParticleTypes`                   | 1 4 | Particle types that can be used as subhalo tracers, given as a space-separated list of particle type numbers. Tracer particles must never be removed from the simulation. We recommend using time-persistent, collisionless particles (e.g. DM & stars). |
| `MinNumPartOfSub`                       | 20 | Minimum number of bound particles required for a subhalo to be resolved, regardless of their particle type.        |
| `MinNumTracerPartOfSub`                  | 10 |   Minimum number of bound particles required for a subhalo to be resolved, of the chosen tracer particle types. |
| `NumTracerHostFinding`                  | 10 |   How many most bound tracer particles are used to identify the host FoF group of subhaloes. The weighting of each particle reflects their binding energy ordering in the previous output. |
| `NumTracersForDescendants`              | 10 |  How many most bound tracer particles are used to identify which subhalo has accreted the core of subhaloes that have disrupted in the current snapshot. |
| `MajorProgenitorMassRatio`              | 0.8 |  The threshold used to identify which subhaloes are central candidates within a Friends of Friends group. Expressed relative to the previous bound mass of the most massive subhalo in said host FoF group. |
| `ReassignParticles`              | - |  If particles that are not of a tracer type (e.g. gas and black holes) will be re-attached to a new subgroup if they are sufficiently far away from their assigned subhalo. **Defaults to being enabled in hydrodynamical runs.** |
| `NumNeighboursForReassignment`              | 10 |  How many nearest tracer particles are used to decide whether a non-tracer particle is re-attached to a different subhalo, if `ReassignParticles` is enabled. |

## Miscellaneous

| <div style="width:275px">Property</div> | <div style="width:50px">Default</div>       | <div style="width:100px">Description</div>       |
| :-------------------------------------- | :----------------------------------------------- | :----------------------------------------------- |
| `SnapshotHasIdBlock`                   | 1 | Whether the simulation outputs have a dataset containing the particle IDs.|
| `ParticleIdNeedHash`                           | 1 | Whether to create a hash map to retrieve particle properties given an ID. |
| `GroupParticleIdMask`                           | - | Hexadecimal mask indicating which digits of the particle IDs are significant. For example, if only the first 4 digits are required (i.e. "1111" in binary), then this would correspond to "F". Only required for peculiar Gadget formats. |
| `SnapshotIdUnsigned`                           | 0 | If the particle IDs are saved as an unsigned integer (4 bytes). |
