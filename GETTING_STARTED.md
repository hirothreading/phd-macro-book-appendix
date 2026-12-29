# Getting started

This guide takes you from an empty computer to your own copies of the figures in the book. You
don't need to have used Julia, Git or an API before. Commands go into a terminal: Terminal on
macOS and Linux, PowerShell on Windows. We have tested everything on a Mac. The steps for Windows and
Linux follow the instructions of each program, so tell us if one of them does not work for you.

How far you need to go depends on what you want:

| You want to | Do steps |
| --- | --- |
| Read the code | None: browse it on GitHub |
| Solve the models that are written in Julia, and plot saved Dynare results | 1 to 3 |
| Also draw the figures that use data | 1 to 5 |
| Solve the Dynare models yourself | 6 |
| Solve the linear models with the New York Fed's DSGE.jl | 1, 2 and 7 |

## 1. Get the code

With [Git](https://git-scm.com/downloads):

```bash
git clone https://github.com/hirothreading/phd-macro-book-appendix.git
cd phd-macro-book-appendix
```

Without Git: on the [repository's page](https://github.com/hirothreading/phd-macro-book-appendix),
choose Code, then Download ZIP. Unpack the file, and use `cd` to go to the folder that contains
`build.jl`. Every command below is run from that folder, unless the step says otherwise.

## 2. Install Julia 1.12

Install Julia with juliaup, its version manager. On macOS and Linux:

```bash
curl -fsSL https://install.julialang.org | sh
```

On Windows:

```powershell
winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
```

Close the terminal, open a new one, and go back to the folder. This installs the newest Julia.
The code was written for Julia 1.12, so add that version and make it the default:

```bash
juliaup add 1.12
juliaup default 1.12
julia --version
```

If you want to keep another version as your default, leave out the second line and write
`julia +1.12` wherever this guide says `julia`.

## 3. Install the packages and build a first figure

```bash
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

This installs the packages at the versions we used. It takes a few minutes, and you do it only
once. Then try a figure that needs no data:

```bash
julia --project=. build.jl nk_determinacy_region
```

The figure is in `output/figures/nk_determinacy_region.pdf`. These commands build a chapter, list
everything there is, and build everything:

```bash
julia --project=. build.jl ch13
julia --project=. build.jl --list
julia --project=. build.jl
```

Without the data of steps 4 and 5, the last command leaves out the figures that need them. It
lists them and ends with an error message that says how to get the data. That is expected: the
other figures are built.

## 4. Get a FRED API key and download the data

Most of the data come from [FRED](https://fred.stlouisfed.org), the database of the Federal
Reserve Bank of St. Louis. FRED is free, but its terms do not let us pass on copies of the data, so
you download them yourself. For that you need an API key: a password that tells FRED which user is
asking.

1. Create a free account at [fredaccount.stlouisfed.org](https://fredaccount.stlouisfed.org), and
   sign in.
2. Open [API Keys](https://fredaccount.stlouisfed.org/apikeys) and request a key.
3. Copy the key. It has 32 characters, all of them digits or lower-case letters.

Now give the key to the terminal. On macOS and Linux:

```bash
export FRED_API_KEY="your key"
```

On Windows, in PowerShell:

```powershell
$env:FRED_API_KEY = "your key"
```

In the same terminal, download the data:

```bash
julia --project=. build.jl --download
```

This takes a few minutes, because FRED limits the number of requests. The files go to `data/fred/`.
You need the key only for downloading, and the terminal forgets it when you close it.

**Keep the key to yourself.** Don't write it into a script or any other file in this folder: if you
later push your copy to GitHub, everyone can read it, and it stays in the Git history even after you
delete it. If that happens, delete the key on the FRED website and request a new one.

To download only what one figure or one chapter needs:

```bash
julia --project=. build.jl --download us_gdp_hp_deviations
```

## 5. Get the Philadelphia Fed's forecasts (three figures)

Three figures in the chapter on the effective lower bound use the Survey of Professional Forecasters
and first-release data. No key is needed, but you download five Excel workbooks by hand and
run a short Python script. [`data/README.md`](data/README.md#spf) has the links and the command. If
you skip this step, the build leaves these three figures out.

## 6. Solve the Dynare models

You don't need MATLAB or Dynare to build the figures, because the results are saved in each model's
`results/` folder. To solve the models yourself:

1. Install MATLAB. Many universities have a licence for their students.
2. Install [Dynare](https://www.dynare.org/download/). We used Dynare 7.2 with MATLAB R2026a. Dynare's
   page says which versions of MATLAB it works with.
3. In MATLAB, add Dynare's `matlab` folder to the path, with the folder where Dynare is on your
   computer. Dynare's [quick start](https://www.dynare.org/resources/quick_start/) shows where to
   find it. On Windows, for example:

   ```matlab
   addpath C:\dynare\7.2\matlab
   ```

4. Go to a model's folder and run its script:

   ```matlab
   cd dynare/rbc_baseline
   run_rbc_baseline
   ```

The script solves the model and replaces the files in `results/`. Then build the figures again
in Julia. Each model's README says what its files contain, and
[`dynare/README.md`](dynare/README.md) lists the models. We have not tested the files with Octave.

The model of Smets and Wouters is estimated on US data, so it needs step 4 first. See
[its README](dynare/smets_wouters_2007/README.md).

## 7. Solve the linear models with DSGE.jl

The folder `dsge/` solves the linear models again with the Julia package of the Federal Reserve Bank
of New York. Its packages are separate from the others and large: allow about 10 minutes and 8 GB of
disk space. Use Julia 1.12 here: we have not tested these packages with a newer version.

```bash
cd dsge
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. run.jl rbc_baseline
```

[`dsge/README.md`](dsge/README.md) explains how a model is written.

## Look inside

To change a parameter and see what happens, work in an interactive session: start
`julia --project=.` and type, for example,

```julia
include("models/nk_determinacy/nk_determinacy_region.jl")
build_figure()
```

Each figure's script is short. Next to it, `model.jl` has the equations and the parameters.
Change one, include the script again, and call `build_figure()` again.

## When something goes wrong

| Message or problem | What to do |
| --- | --- |
| `julia: command not found` | Close the terminal and open a new one after installing Julia |
| `Package ... is required but does not seem to be installed` | Run the `Pkg.instantiate()` command of step 3 in this folder |
| A warning that the manifest was resolved with a different Julia version | Use Julia 1.12 (step 2) |
| `The environment variable FRED_API_KEY is not set` | Set the key in the same terminal in which you run the download (step 4) |
| `FRED refused the request` | Check that you copied the whole key. If only some series fail, wait a minute and download again |
| `Left out ...` | The figure needs data that you have not downloaded (steps 4 and 5) |
| Your figure differs slightly from the book's | Statistical agencies revise their data. The book uses data downloaded in December 2026 |

If you find a mistake in the code or in this guide, please
[open an issue](https://github.com/hirothreading/phd-macro-book-appendix/issues). Say which command
you ran, and paste the full message. Leave your API key out of it.
