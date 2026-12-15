# quacs-toy-config
A CheMPAS-A QUACS configurations for a set of toy parameterizations

These toy parameterizations are being used to demo the prototype QUACS toolkit as
it is being iteratively developed. The QUACS prototype and these toy configurations
are not intended for real science applications.


## Dependencies

To follow these instructions, you will need to have:
* [Docker Desktop](https://docs.docker.com/get-docker/desktop/) or [podman](https://podman.io/)
  installed and running
* [git](https://git-scm.com/install/)

NOTE: If you are using Docker on Linux, you may need to use `sudo docker` instead
of `docker` in the following. Probably better to use podman.

## Building CheMPAS-A and toy-config images

### Clone the CheMPAS-A repo and build the CheMPAS inage

1. We suggest cloning in the same folder this repo was cloned in so you end up with:
   ```bash
   ├── parent_folder
   │   ├── CheMPAS-A
   │   ├── quacs-toy-config
   ```
   (But, these instructions will still work if you clone CheMPAS-A elsewhere.)

   Clone the `NCAR/CheMPAS-A` repository and checkout the `proto-quacs` branch:
   ```base
   git clone https://github.com/NCAR/CheMPAS-A.git -b proto-quacs
   cd CheMPAS-A
   ```

2. From the `CheMPAS-A/` folder, first build the dependencies (this will take a few minutes):

   ```bash
   docker build --target dev -t chempas-deps -f docker/Containerfile .
   ```

3. Next, build CheMPAS-A (this will also take a few minutes):
   ```bash
   docker build --target build -t chempas -f docker/Containerfile .
   cd ..
   ```
---

### Build and run the QUACS toy parameterization image

1. The last image we'll need to build is the `quacs-toy-config` image, from the folder
   where you cloned the `quacs-toy-config` repo:
   ```bash
   cd quacs-toy-config
   docker build -t quacs-toy -f Containerfile .
   ```

   This step is needed simply to have an image that includes
   both the pre-built CheMPAS-A and the configuration and paramterization files
   for `quacs-toy-config`, and to load some extra dependencies we'll use for
   visualizing the output.

2. Next, start up a container from the `quacs-toy` image and prceed to the next step:
   ```bash
   mkdir -p output
   docker run -v "$(pwd)"/output:/output -it quacs-toy bash
   ```

   The `-v` argument mounts a local folder in the `quacs-toy-config` folder named
   `output` to a folder of the same name in the root of the container. You can use
   this to access images plotted from MPAS output locally.

---

## Running simulations

The build steps only need to be run once. The following sets of instructions do not
need to be run sequentially.

### Download data and run the JW baroclinic wave scenario with QUACS conformance checks

These steps should be run inside the container you started in the previous step.

1. **Download the 480-km mesh and test case** (into the `data/` directory):
   ```bash
   quacs/download_data.sh data
   ```

2. **Run the Jablonowski-Williamson baroclinic wave test**:
   ```bash
   quacs/run_jw_test.sh [NPROCS]
   ```
   `NPROCS` is the number of MPI ranks (default: 1). For example, with 2 ranks:
   ```bash
   quacs/run_jw_test.sh 2
   ```
   Output is written to `data/jw_480km/output.nc`.

   The test runs the QUACS conformance checks in `quacs/conformance_config.py` at the
   start of the run and in every time step, and fails unless every check passes on
   every MPI rank. The results are at the end of `data/jw_480km/log.atmosphere.0000.out`.

   If the checks pass, you should see this at the end of MPAS's output to `stdout`:
   ```bash
    QUACS conformance: 21 of 21 checks passed.
     atmosphere_model succeeded
   
   === JW baroclinic wave test PASSED ===
     Output: /mpas/data/jw_480km/output.nc
   -rw-r--r-- 1 root root 72M Dec  2 19:47 output.nc
   ```

    To see the output from each conformance check, run:
    ```bash
    cat data/jw_480km/log.atmosphere.0000.out
    ```

    Right before the atmosphere core finishes, you should see:
    ```
    QUACS conformance: 21 of 21 checks passed.
      PASS quacs_check_cell_visits: every grid cell is visited once per run and keeps its value between runs
      PASS quacs_check_cell_flag: a bool variable holds what it was set to
      PASS quacs_check_cell_value: a float variable holds a fraction, and a local scalar reaches the function
      PASS quacs_check_cell_tag: a grid cell reads the variables of its own column
      PASS quacs_check_level: a column that starts at the surface steps upward
      PASS quacs_check_depth: a column that starts at the top steps downward
      PASS quacs_check_column_levels: a column has every level of the grid
      PASS quacs_check_column_swept: every column is visited
      PASS quacs_check_surface: select_surface_cell selects the lowest grid cell
      PASS quacs_check_model_top: select_model_top selects the highest grid cell
      PASS quacs_check_interface_number: upper() and lower() name the interfaces of the selected grid cell
      PASS quacs_check_interface_cell: a column that starts at the surface steps upward
      PASS quacs_check_neighbours: above() and below() name the grid cells next to an interface
      PASS quacs_check_is_boundary: only the surface and the model top are missing a grid cell
      PASS quacs_check_cell_interfaces: a grid cell reads its own upper and lower interfaces
      PASS quacs_check_read_only: setting a variable of the wrong shape raises ReadOnlyVariableError
      PASS quacs_check_fixed_cell: is not changed by a function that is not allowed to set it
      PASS quacs_check_fixed_interface: is not changed by a function that is not allowed to set it
      PASS quacs_check_fixed_column: is not changed by a function that is not allowed to set it
      PASS quacs_check_tracer: a transported variable that starts uniform stays uniform
      PASS quacs_check_vertical_order: 'base_state_pressure' decreases from the surface to the model top
    
    ********************************************************
       Finished running the atmosphere core
    ********************************************************
    ```
---

### Run the simple configuration

Next, let's try swapping out the conformance tests with the simple toy parameterization set from
this repo.

0. If you haven't yet downloaded the data while in the container, run:
   ```bash
   quacs/download_data.sh data
   ```

1. Run the simple toy configuration with `NPROC` cores with:
   ```bash
   quacs-toy-config/simple/run_chempas_config.sh [NPROC]
   ```

   Without the conformance tests enabled, the output will look like a regular MPAS
   run, but you should see the new QUACS variables in the output file:
   ```bash
   ncdump data/jw_480km/output.nc -v foo
   ```

2. Plot the output and save it to the mounted folder:
   ```bash
   python3 quacs-toy-config/simple/mpas/plot_output.py --outdir /output
   ```

   You should see two images in the output folder that compare `pressure_base`,
   `foo`, and `bar`:

   ![Column Averages](simple/expected_plots/column_average.png)

   ![profiles](simple/expected_plots/profiles.png)

4. Have fun!
   Go ahead and modify the parameterizations and see what happens. If you
   change the in the running container, you only need to re-run the
   `run_simple.sh` script and replot the output. If you change them locally,
   you'll need to rebuild just the `quacs-toy` image to pull the changes
   into the container.

---

### Run a simplified Chapman configuration with MICM

The `chapman` configuration solves gas-phase chemistry with
[MICM](https://github.com/NCAR/micm), using the `MicmChemistry` parameterization that
comes with QUACS. Photolysis rate constants are calculated using a custom
parameterization named `photo-bomb`. The simplified mechanism is:

```
O2 + light -> O + O
O + O2 + M -> O3 + M
O3 + light -> O + O2
O + O3     -> O2 + O2
```

0. If you haven't yet downloaded the data while in the container, run:
   ```bash
   quacs/download_data.sh data
   ```

1. Run the Chapman configuration with `NPROC` cores with:
   ```bash
   quacs-toy-config/chapman/run_chempas_config.sh [NPROC]
   ```

   The species are in the output file, with the variables that the parameterizations
   set:
   ```bash
   ncdump -h data/jw_480km/output.nc | grep -E "ozone|oxygen|air_"
   ```

2. Plot the output and save it to the mounted folder:
   ```bash
   python3 quacs-toy-config/chapman/mpas/plot_output.py --outdir /output
   ```

   You should see something like:
   ```
   ozone at the start, everywhere:         0.100 mg kg-1
   ozone at the end, highest level:        0.100 to 5.467 mg kg-1
   ozone at the end, lowest level:         0.100 mg kg-1
   largest atomic oxygen at the end:       1.05e-03 mg kg-1
   smallest and largest oxygen at the end: 0.2314 and 0.2314 kg kg-1
   ```

   You should also see two images in the output folder:

   ![Ozone profiles](chapman/expected_plots/ozone_profiles.png)

   ![Ozone maps](chapman/expected_plots/ozone_maps.png)

---

### Run simplified Chapman with Wesely dry deposition

This is the same as the QUACS configuration above, but with additional species
added and dry deposition applied to most of the species during the solve.

This one runs with a different MPAS configuration that can supply the
land cover information needed by the Wesely dry deposition parameterization.

0. If you haven't yet downloaded the data while in the container, run:
   ```bash
   quacs/download_data.sh data
   ```

1. Run the Chapman configuration with `NPROC` cores with:
   ```bash
   quacs-toy-config/dry_deposition/run_chempas_config.sh [NPROC]
   ```

   The species are in the output file, with the variables that the parameterizations
   set:
   ```bash
   ncdump -h data/cfsr_480km/output.nc | grep -E "ozone|oxygen|air_"
   ```

2. Plot the output and save it to the mounted folder:
   ```bash
   python3 quacs-toy-config/dry_deposition/mpas/plot_output.py --outdir /output
   ```

   You should see something like:
   ```
   ozone at the start, everywhere:         0.100 mg kg-1
   ozone at the end, highest level:        0.416 to 4.064 mg kg-1
   ozone at the end, lowest level:         0.100 mg kg-1
   smallest and largest oxygen at the end: 0.2314 and 0.2314 kg kg-1
   ```

   You should also see two images in the output folder:

   ![Ozone profiles](dry_deposition/expected_plots/ozone_profiles.png)

   ![Ozone maps](dry_deposition/expected_plots/ozone_maps.png)

