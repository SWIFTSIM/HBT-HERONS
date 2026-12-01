# SWIFT pipeline

Scripts to automate running HBT-HERONS on a SWIFT simulation in COSMA. They generate the
configuration file, and submit the following SLURM jobs, each depending on the previous
one completing successfully:

1. Particle splitting information, if particle splitting was enabled in the simulation
   (see `../particle_splitting`).
2. HBT-HERONS.
3. Sorting of the HBT-HERONS catalogues into a single file per output, with subhaloes in
   ascending TrackId (see `../../catalogue_cleanup`). These are saved in
   `HBT-HERONS/sorted_catalogues`, without particle IDs or potential energies. A
   `Subhalos/SOAPIndex` dataset is added, giving the index of each subhalo in the
   corresponding SOAP catalogue. Each sorted catalogue is made read only once it has
   been written.

# Usage

The scripts must be run from this directory. The simulation folder should contain
`used_parameters.yml` and an empty `HBT-HERONS` folder. To start halo finding:
```bash
./start_halo_finding.sh <PATH_TO_SIMULATION>
```
This copies the submission scripts and `clean_HBT.sh` (see below) into the `HBT-HERONS`
folder and processes all snapshots that exist at the time of submission.

To process snapshots that were created after the last submission (e.g. for an ongoing
simulation), run:
```bash
./continue_halo_finding.sh <PATH_TO_SIMULATION>
```
This also submits sorting jobs for any completed HBT-HERONS catalogues which do not have a
sorted counterpart.

The submission scripts in `submission_scripts` assume that a virtual environment was
created by running `../create_cosma_env.sh` within `toolbox/swiftsim`.

# Cleaning up

HBT-HERONS saves two types of files for each output: `SubSnap` files, which contain the
subhalo catalogues, and `SrcSnap` files, which are only needed to restart HBT-HERONS from
the following output. To clean up the `HBT-HERONS` folder, run the copy of `clean_HBT.sh`
in that folder:
```bash
<PATH_TO_SIMULATION>/HBT-HERONS/clean_HBT.sh
```
If `N` is the last output HBT-HERONS has completed (the last line of `timing.log`), this
makes the `SubSnap` files of outputs up to and including `N` read only, and deletes the
`SrcSnap` files of outputs up to and including `N-1`. The `SrcSnap` files of `N` are kept
in case HBT-HERONS needs to be restarted, and are deleted once `N` is the last output
(`MaxSnapshotIndex` in `config.txt`). The script can be run at any time, and as many
times as needed.
