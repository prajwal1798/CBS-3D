# Windows with WSL2

The Windows Subsystem for Linux runs a real Ubuntu inside Windows 10 (version 2004 or later) and
Windows 11. CBS3D then builds and runs exactly as on Linux, including MPI runs on all cores. This
is the recommended route on Windows.

## 1. Install Ubuntu in WSL2

Open **PowerShell as administrator** and run:

```powershell
wsl --install -d Ubuntu-24.04
```

Restart when asked. Ubuntu opens and asks for a Linux user name and password (they are
independent of your Windows account). Then update it:

```console
$ sudo apt update && sudo apt upgrade -y
```

```{tip}
Give WSL enough memory and cores for larger meshes. Create `C:\Users\<you>\.wslconfig` with

    [wsl2]
    memory=24GB
    processors=16

and run `wsl --shutdown` in PowerShell once, so that the new limits apply.
```

## 2. Build CBS3D

Inside the Ubuntu terminal follow the [Ubuntu guide](ubuntu.md) from step 1. Keep the code and
the runs **inside the Linux file system** (`/home/<user>/...`), not under `/mnt/c/...`. Access to
Windows drives from WSL is many times slower, and runs that write large outputs there become slow.

## 3. Files between Windows and WSL

- From Windows, the Linux files are under `\\wsl$\Ubuntu-24.04\home\<user>` in File Explorer.
- From Linux, the Windows drives are under `/mnt/c`, `/mnt/d`, ...

To view results, install [ParaView for Windows](https://www.paraview.org/download/) and open the
`.pvd` file through the `\\wsl$` path, or copy the `output/` folder to a Windows drive first.

## 4. Gmsh with a graphical window

The `gmsh` program from the Python environment opens its graphical interface in WSL on Windows 11
(WSLg) with no extra steps:

```console
$ source ~/cbs3d_env.sh
$ gmsh examples/01_lid_driven_cavity/geometry/ldc_slab.geo
```

On Windows 10 you can install Gmsh for Windows separately to look at geometries; meshing itself
needs no window.
