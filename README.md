
---

## Frequency Response (Bode Plot)

---

For installer downloads and source code, please visit our GitHub Pages site:  
[BodePlotter](https://github.com/BodePlotter/BodePlotter)  
You can also browse the latest releases on GitHub:  
[Releases](https://github.com/BodePlotter/BodePlotter/releases)

---

## Table of Contents
1. [Features](#features)
2. [Example RC Band Pass Filter Circuit](#example-rc-band-pass-filter-circuit)
3. [TINA-TIV9 Simulation of the Circuit](#tina-tiv9-simulation-of-the-circuit)
4. [Screen shots of bodeplots](#screen-shots-of-bodeplots)
5. [Software Usage](#software-usage)
6. [Command Line Options](#command-line-options)
7. [Recommended Display](#recommended-display)
8. [Oscilloscope Setup](#oscilloscope-setup)
9. [Install on Windows 11](#install-on-windows-11)
10. [Install USB Driver for Windows 11](#install-usb-driver-for-windows-11)
11. [Install the .deb Package on Mint Linux (22.3)](#install-the-deb-package-on-mint-linux-223)
12. [Grant USB User Permissions (udev Rule)](#grant-usb-user-permissions-udev-rule)
13. [Prevent usb_serial_simple from Claiming the Scope](#prevent-usb_serial_simple-from-claiming-the-scope)
14. [Remove the .deb Package on Mint Linux (22.3)](#remove-the-deb-package-on-mint-linux-223)
15. [Build the .deb Package](#build-the-deb-package)
16. [Windows Build Process](#windows-build-process)
17. [Issues](#issues)

---

## Features
### 1. Python Application with Briefcase
- Generates Bode plots.
- Accumulates peak FFT values.
- Displays an oscilloscope view.
- Offers X-Y mode and Lissajous pattern displays.
- Provides alternative plotting using the Matplotlib option for all chart types.
- Displays Smith charts using the Matplotlib option.
- Currently supports the OWON HDS320S (OWON HDS2202S is not tested but uses the same SCPI Interface)

### 2. OWON HDS320S Oscilloscope + Multi-Meter + Waveform Generator
- **Bandwidth:** 200 MHz  
  **Sample Rate:** 1 GS/s.
- **Sine Wave Generator:** 0.1 Hz to 30 MHz.
- Outputs 300 samples per channel from the screen via SCPI.

### 3. Additional Information
- [OWON HDS300 Series Digital Oscilloscope](https://www.owonna.com/products_owon_hds300_series_digital_oscilloscope)
- [SCPI Interface for OWON HDS320S](https://owonna.com/software/Application/HDS200_Series_SCPI_Protocol.pdf)


---

## Example RC Band Pass Filter Circuit

- This example uses a passive RC Band Pass Filter.
- Measured values of the RC band pass filter circuit using the HDS320S multi-meter function:
  - **R1**: Resistance of the lower cutoff resistor = 1.46kΩ
  - **C1**: Capacitance of the lower cutoff capacitor = 105.89nF
  - **R2**: Resistance of the upper cutoff resistor = 2.93kΩ
  - **C2**: Capacitance of the upper cutoff capacitor = 1.02nF

---

### Lower Cutoff Frequency (f1)

```math
f1 = 1 / (2 * π * R1 * C1)

Given:
R1 = 1.46 [kΩ] = 1460 [Ω]
C1 = 105.89 [nF] = 105.89 × 10^-9 [F]

f1 = 1 / (2 * π * 1460 * 105.89 × 10^-9) ≈ 1029.5 [Hz]
```

---

### Upper Cutoff Frequency (f2)

```math
f2 = 1 / (2 * π * R2 * C2)

Given:
R2 = 2.93 [kΩ] = 2930 [Ω]
C2 = 1.02 [nF] = 1.02 × 10^-9 [F]

f2 = 1 / (2 * π * 2930 * 1.02 × 10^-9) ≈ 53.254 [kHz]
```

---

## TINA-TIV9 Simulation of the Circuit

The circuit was simulated using TINA-TIV9 software. Below is the visual representation of the circuit setup:

![TINA-TIV9 Circuit Simulation](./media/image1.png)

---

### TINA-TIV9 Simulation Results

The simulation provided the following results, showcasing the circuit's behavior:

![TINA-TIV9 Simulation Results](./media/image2.jpeg)

---

### Bode Plots Using OWON HDS320S

The Bode plots were generated using the OWON HDS320S oscilloscope in conjunction with the Bode-Plots Python application:

![Bode Plots with OWON HDS320S](./media/image3.png)

---

### Screen shots of bodeplots

### HDS320S Magnitude/Phase Bode Plotter window before Measurements or playback

![HDS320S Magnitude/Phase Bode Plotter window before Measurements or playback](./media/Screenshot_001.png)

---

### HDS320S Magnitude/Phase Bode Plotter window Playback Dark Theme

![HDS320S Magnitude/Phase Bode Plotter window Playback Dark Theme](./media/Screenshot_002.png)

---

### HDS320S Magnitude/Phase Bode Plotter window Playback Light Theme

![HDS320S Magnitude/Phase Bode Plotter window Playback Light Theme](./media/Screenshot_003.png)

---

### HDS320S Magnitude/Phase Bode Plotter window 1MHz to 10MHz getting into the noise floor

![HDS320S Magnitude/Phase Bode Plotter window 1MHz to 10MHz getting into the noise floor](./media/Screenshot_004.png)

---

### Watch the HDS320S Magnitude/Phase Bode Plotter window and MatPlotLib windows Playback Video

[Watch the HDS320S Magnitude/Phase Bode Plotter window and MatPlotLib windows Video](./media/HDS320S-bode-plots-0.0.6.mp4)

---

## Software Usage
1. Launch the software via the command line (`bodeplots`) or from the menu.
2. Verify oscilloscope settings and input desired parameters.
3. Click **Search and Setup Oscilloscope** to initialize.
4. Click **Start Measurements** (takes about 15 to 30 minutes).
5. After completion, load the JSON log file for playback and analysis.

---

## Command Line Options

- All inputs are used for Windows 11 process spawning except for `--base-port`.
- If the `--base-port` option is not specified, local ports 5001, 5002, 5003, and 5004 will be used to communicate with the Matplotlib windows.

```bash
usage: bodeplots.exe [-h] [--plot-type {XY,MP,FFT,SC,BODEPLOTTER}]
                     [--start-decade START_DECADE] [--stop-decade STOP_DECADE]
                     [--points-per-decade POINTS_PER_DECADE]
                     [--base-port BASE_PORT] [--leave-logs]

BodePlots Application

options:
  -h, --help            show this help message and exit
  --plot-type {XY,MP,FFT,SC,BODEPLOTTER}
                        Select the type of plot to display. Options: XY, MP,
                        FFT, SC, or BODEPLOTTER.
  --start-decade START_DECADE
                        Specify the starting decade for data processing.
  --stop-decade STOP_DECADE
                        Specify the ending decade for data processing.
  --points-per-decade POINTS_PER_DECADE
                        Specify the number of points per decade for the plot.
  --base-port BASE_PORT
                        Specify first IP port for + 0, + 1, + 2, + 3 ports.
  --leave-logs          Leave log files and temp directories intact on exit
                        and, on Linux, output logs to console.
````

---

## Recommended Display
1. 4K Display (4096x2160) preferred; minimum 1600x1200 resolution.
2. VirtualBox with Mint Linux 22.3 works well.

---

## Oscilloscope Setup
1. Connect the oscilloscope to your PC using a USB cable (preferably with Ferrite Rings to reduce noise).
2. Set HDS320S to default:
   - Press **System** → **F3 (Default Setting)** → Confirm.
3. Connect probes:
   - CH1 (yellow lead) to circuit input.
   - CH2 (blue lead) to circuit output.
   - Gen Out to input ground.

---

## Install on Windows 11
1. Download [Bode-Plots-0.0.7.msi](https://github.com/BodePlotter/BodePlotter/releases/download/0.0.7/Bode-Plots-0.0.7.msi) and double-click it in File Explorer.
2. Follow the installation prompts: **Next** → **Next** → **Finish**.
3. Open "Bode" from the Windows Start menu.
4. Adjust vertical height as needed.
5. [Install USB Driver for Windows 11](#install-usb-driver-for-windows-11) using Zadig.

---

## Install USB Driver for Windows 11

1. **Download and Install Zadig**  
   Download [zadig-2.9.exe](https://github.com/pbatard/libwdi/releases) to install the drivers for the OWON HDS320S.

2. **Allow Device Changes**  
   When prompted, allow Zadig to change Windows 11 device settings by clicking the **Yes** button.  
   ![Allow Zadig to change Windows 11 device settings](./media/zadig-001.png)

3. **Allow Updates**  
   When prompted, allow Zadig to check for updates by clicking the **Yes** button.  
   ![Allow Zadig to check for updates](./media/zadig-002.png)

4. **Detect USB Device**  
   Ensure your HDS320S is plugged in and powered on. Zadig should detect the USB device otherwise select from list.  
   ![Zadig detects USB device](./media/zadig-003.png)

4. **Detect USB Device**  
   Correctly selected USB device will have USB ID 5345 1234.  
   ![Zadig detects USB device](./media/zadig-004.png)

5. **Select the Correct Driver**  
   In the driver details, rename the device to **OWON HDS320S**. Then, use the drop-down arrow to select **libusb-win32 (v1.4.0.0)**.  
   ![Select libusb-win32 driver](./media/zadig-005.png)

6. **Install the Driver**  
   Click the **Install Driver** button and wait for the installation to complete.  
   ![Install Driver](./media/zadig-006.png)

7. **Successful Installation**  
   Zadig should report that the driver was installed successfully.  
   ![Driver installed successfully](./media/zadig-007.png)

---

## Install the .deb Package on Mint Linux (22.3)
1. Download: [bodeplots_0.0.7-1~linuxmint-zena_amd64.deb](https://github.com/BodePlotter/BodePlotter/releases/download/0.0.7/bodeplots_0.0.7-1~linuxmint-zena_amd64.deb).
2. Open a terminal and run:
   ```bash
   sudo apt install ./bodeplots_0.0.7-1~linuxmint-zena_amd64.deb
   ```
> **Note:** If you install the `.deb` file from inside your home directory (such as `~/Downloads`), `apt` may display a harmless notice (`N: Download is performed unsandboxed as root... Permission denied`) because the `_apt` system user cannot access private home folders. The package still installs normally. To avoid this message, move or copy the file to `/tmp` before installing:
> ```bash
> cp ./bodeplots_0.0.7-1~linuxmint-zena_amd64.deb /tmp/
> sudo apt install /tmp/bodeplots_0.0.7-1~linuxmint-zena_amd64.deb
> ```


## Grant USB User Permissions (udev Rule)

1. Run lsusb in your terminal with the HDS320S plugged in and turned on to find its Vendor ID and Product ID (for Owon/Lilliput devices, this is commonly 5345:1234 or similar).
2. Create the rule file:

```bash
   sudo nano /etc/udev/rules.d/40-usb-osci-SCPI.rules
   ```

3. Paste this exact line (replacing 5345 and 1234 if your lsusb output shows different IDs):

```bash 
   # lsusb |grep Owon
   # Bus 003 Device 014: ID 5345:1234 Owon PDS6062T Oscilloscope
   SUBSYSTEM=="usb", ATTR{idVendor}=="5345", ATTR{idProduct}=="1234", MODE="0666"
   SUBSYSTEM=="usb", ATTR{idVendor}=="5345", ATTR{idProduct}=="1234", MODE="0666"
   ```

4. Save (Ctrl+O, Enter, Ctrl+X), reload the rules, and unplug/replug the USB cable:

```bash
   sudo udevadm control --reload-rules \&\& sudo udevadm trigger
   ```

## Prevent usb_serial_simple from Claiming the Scope

1. Add the driver to modprobe blacklist:

```bash
   echo "blacklist usb_serial_simple" | sudo tee /etc/modprobe.d/blacklist-owon-serial.conf
   ```

2. Unload the driver immediately for your current session:

```bash
   sudo modprobe -r usb_serial_simple
   ```

3. Update initramfs so the blacklist persists across reboots:

```bash
   sudo update-initramfs -u
   ```

---

## Remove the .deb Package on Mint Linux (22.3)

1. Open a terminal and run:

```bash
   sudo apt purge bodeplots
   ```

---

## Build the .deb Package

1. Use Live Mint (22.3) via VirtualBox or a local installation (Run Update Manager to update all packages as of 23-Dec-2026).
2. Download: [bodeplots-source-code.tgz](https://github.com/BodePlotter/BodePlotter/releases/download/0.0.7/bodeplots-source-code.tgz).
3. Follow these steps:

```bash
   mkdir BodePlotter-ScopeFFT
   mv ~/Downloads/bodeplots-source-code.tgz BodePlotter-ScopeFFT
   cd BodePlotter-ScopeFFT
   apt update
   sudo apt install python3-virtualenv git
   virtualenv bodeplotter -p python
   source bodeplotter/bin/activate
   pip install --upgrade pip
   pip install briefcase numpy dearpygui matplotlib pyusb scipy screeninfo PyQt5
   tar zpxvf bodeplots-source-code.tgz
   cd bodeplots
   rm -rf build 
   briefcase create
   briefcase update -r
   briefcase build linux
   briefcase package linux -p deb --adhoc-sign
   # LIBGL_ALWAYS_SOFTWARE=1 bodeplots --leave-logs
   ```

Package file location: `dist/bodeplots_0.0.7-1~linuxmint-zena_amd64.deb`.

> **Prerequisites for TkAgg plotting (all 4 Matplotlib plot types):** The bundled
> matplotlib subprocesses render via the Tk backend (TkAgg) because the Qt backends
> segfault on some Mint/Ubuntu Qt stacks. The `.deb` declares `python3-tk`, `libtk8.6`,
> and `libtcl8.6` in its `Depends`, so installing the `.deb` pulls these in
> automatically. If you build from source and Tk is missing, install them before
> `briefcase create`:
>
> ```bash
> sudo apt install -y python3-tk libtk8.6 libtcl8.6
> ```
>
> The source tarball also bundles a `_tk/` directory (tkinter + `_tkinter.so`) as a
> fallback, so TkAgg works even when the system tkinter is absent.

> **Runtime note (virtualised graphics):** On VirtualBox / VMs without a stable OpenGL
> stack, launch with software rendering to avoid GLX segfaults when Matplotlib windows
> open:
>
> ```bash
> LIBGL_ALWAYS_SOFTWARE=1 bodeplots --leave-logs
> ```
>
> `LIBGL_ALWAYS_SOFTWARE=1` forces Mesa's software rasteriser (llvmpipe) instead of the
> virtual GPU. The four Matplotlib plot windows (MP, FFT, XY, Smith) then render via
> TkAgg without crashing. On bare-metal with a working GPU you normally do not need this.

---

## Windows Build Process

### Environment Setup for Windows 11

1. **Install Latest Microsoft Visual C++ Redistributable**:
   * [Documentation](https://learn.microsoft.com/en-gb/cpp/windows/latest-supported-vc-redist)
   * [Download vc_redist.x64.exe](https://aka.ms/vc14/vc_redist.x64.exe)

2. **Install Git**:
   * [Git Download Page](https://git-scm.com/downloads/win)
   * [Direct Download](https://github.com/git-for-windows/git/releases/download/v2.56.1.windows.2/Git-2.56.1.2-64-bit.exe)

3. **Install Python and dependencies via PowerShell**:
   *(Note: Python 3.12 is recommended if pre-built `PyQt5` and `dearpygui` Windows wheels fail to resolve on 3.13.)*

   ```powershell
   mkdir C:\BodePlotter-ScopeFFT
   cd C:\BodePlotter-ScopeFFT

   # Download/install Python 3.13.2 if not already installed:
   # https://www.python.org/ftp/python/3.13.2/python-3.13.2-amd64.exe
   # Or via winget (Python 3.12): winget install --id Python.Python.3.12 --source winget

   py -3.13 -m venv bodeplotter
   .\bodeplotter\Scripts\Activate.ps1
   python -m pip install --upgrade pip
   pip install briefcase "numpy<2.3" dearpygui "matplotlib==3.10.3" pyusb scipy screeninfo PyQt5 scikit-rf psutil
   ```

4. **Extract source code and build**:
   * Download and extract [bodeplots-source-code.tgz](https://github.com/BodePlotter/BodePlotter/releases/download/0.0.7/bodeplots-source-code.tgz) into `C:\BodePlotter-ScopeFFT\bodeplots`.

   ```powershell
   # cd C:\BodePlotter-ScopeFFT
   # .\bodeplotter\Scripts\Activate.ps1
   cd .\bodeplots
   
   # Vendor Tcl/Tk into _tk/
   .\setup_tk.ps1

   # Stop any running copy (a live process locks the installed files and
   # makes the upgrade fail with "Error writing to file")
   Get-Process | Where-Object { $_.Path -like "*Bode-Plots*" } | Stop-Process -Force -ErrorAction SilentlyContinue

   # Clean any previous build artifacts
   Remove-Item -Recurse -Force .\build -ErrorAction SilentlyContinue

   # Create, update dependencies, and build the Windows app
   briefcase create windows app
   briefcase update -r
   briefcase build -v

   # Normalize file attributes so WiX does not pack download locks into product.cab
   Get-ChildItem .\build\bodeplots\windows\app -Recurse -File | ForEach-Object {
       $_.Attributes = 'Normal'
       Unblock-File $_.FullName -ErrorAction SilentlyContinue
   }

   # Briefcase (>= 0.4.8) already converts LICENSE into LICENSE.rtf during
   # `briefcase create`/`briefcase update` (see platforms/windows install_license),
   # so no manual copy is required. Only copy a pre-built LICENSE.rtf into the
   # WiX build folder as a fallback if the licence dialog still fails:
   if (-not (Test-Path .\build\bodeplots\windows\app\LICENSE.rtf)) {
      $text = (Get-Content .\LICENSE -Raw) -replace '\\', '\\' -replace '\{', '\{' -replace '\}', '\}' -replace "`r?`n", "\par`r`n"
      "{\rtf1\ansi\deff0{\fonttbl{\f0 Consolas;}}\fs20 $text}" | Set-Content .\LICENSE.rtf -Encoding ASCII
      Copy-Item .\LICENSE.rtf .\build\bodeplots\windows\app\LICENSE.rtf -Force
   }


   # Package the .msi installer
   briefcase package windows --adhoc-sign

   # Install for all users (system_installer = true in pyproject.toml puts the app
   # in C:\Program Files\Bode Plotter\Bode-Plots) and launch
   msiexec /i "dist\Bode-Plots-0.0.7.msi"
   & "C:\Program Files\Bode Plotter\Bode-Plots\bodeplots.exe"
   ```

   Packaged MSI location: `dist\Bode-Plots-0.0.7.msi`.

   > **Windows packaging notes (Briefcase >= 0.4.8):**
   > - **`bundle = "0.1"` must be kept as-is.** Briefcase derives the MSI ProductCode
   >   GUID from `bundle` + app name; `0.1.bodeplots` yields `36D9B940-53D8-5D9B-9240-59272DC72585`,
   >   which is the GUID embedded in the 0.0.6 installer. Changing `bundle` (e.g. to
   >   `com.bodeplotter`) produces a different GUID and Windows will treat the new MSI as a
   >   *separate* product instead of an upgrade of Bode-Plots.
   > - **`system_installer = true`** under `[tool.briefcase.app.bodeplots.windows]` selects the
   >   per-machine install scope (`Install for all users of this machine`), matching the 0.0.6
   >   MSI (`ProgramFiles64Folder`). Without it, Briefcase 0.4.8 defaults to a per-user install
   >   under `%LOCALAPPDATA%\Programs`, which is the folder that triggers "Error writing to
   >   file" when a previous copy is still running.
   > - **`license-files = ["LICENSE"]` is correct.** Keep plain text; Briefcase converts it to
   >   RTF automatically for the WiX licence dialog. Listing `LICENSE.rtf` instead would also
   >   push binary RTF into the `.deb` copyright file on Linux.
   > - **`allow_subprocesses = true` is required.** The four Matplotlib windows are launched as
   >   separate processes (`sys.orig_argv[0]`); Briefcase issue #3078 means `sys.executable`
   >   now points at the bundled `src/python.exe`, which rejects `--plot-type`.
   > - The source tarball ships `LICENSE.rtf` alongside `LICENSE` purely as an offline
   >   fallback for the WiX licence dialog; it is not referenced by `pyproject.toml`.

5. **Optional — Launch with Headless Matplotlib Backend**:
   If the application crashes on startup due to a GUI backend conflict, run it with `MPLBACKEND` set to `Agg`:

   ```powershell
   \$env:MPLBACKEND = "Agg"
   & "C:\Program Files\Bode Plotter\Bode-Plots\bodeplots.exe"
   ```

---

## Issues

1. **Smith Chart Normalization:**
   * The Smith chart is currently not normalized. When the magnitude for an active filter exceeds 0 dB, the plot area scales dynamically to accommodate the data, causing the rendered chart to extend outside the standard Smith chart boundaries.

2. **Matplotlib Performance on Windows 11:**
   * On Windows 11, Matplotlib may struggle to keep pace at higher playback speeds where the slider value is less than 0.6:
      * If Matplotlib is selected, starting measurements or playback takes approximately 25 seconds for the first window (socket connection to scope dominates), with subsequent windows loading in parallel. Cached runs (after scope startup) take ~17 seconds per window.
     * Matplotlib windows are not automatically closed when DearPyGui exits, which can leave log files and temporary files in the user’s TEMP directory.
        * `bodeplots` will clear `BodePlotter_*` directories in `%TEMP%` that are older than 10 minutes (600 seconds) at startup.
     * Using Matplotlib within threads makes DearPyGui unstable; therefore, a new process per Matplotlib window is used instead.
        * **Window positioning on Windows 11:** Windows 11 DWM ignores initial `geometry()` calls on unrealized Tk windows, causing them to stack in the top-left corner. This is fixed by:
          * Deferred repositioning via `win.after(150, _reposition)` in all 4 managers (waits for Windows 11 to map the window, then re-applies position).
          * Position persistence via `window_positions.json` under `%LOCALAPPDATA%\Bode-Plots\mplconfig\` so user drags become the new default across runs.
          * DPI-aware fallback for coordinates beyond the virtual desktop.
        * **Backend selection:** Windows uses TkAgg (forced via `MPLBACKEND=TkAgg` in subprocess environment) because the bundled `_tk/` directory provides a stable Tk runtime. The Qt path (`qtagg`) works on Linux but is not used on Windows to avoid OpenGL/Qt stack conflicts.

3. **Current Implementation:**
   * Using the `console_app` flag in `pyproject.toml` to open a blank console. The advantage of the console is that you can press `CTRL+C` to close all Bode-Plots windows.
   * It is recommended to stop active measurements or playback before proceeding, allowing port connections to close gracefully without generating crash dumps.
   * If you would like to hide the console, consider creating a `bode-plots.vbs` script. If you encounter issues with invalid characters, open the file in Notepad++, select **Encoding → Convert to ANSI**, and then save the file. For example:

      ```vbscript
      Set WshShell = CreateObject("WScript.Shell")
      WshShell.Run "cmd /c bodeplots.exe", 0, True
      Set WshShell = Nothing
      ```

---


