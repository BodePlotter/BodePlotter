"""

© 2025, 2026 by Bode Plotter

MIT License

Copyright (c) [2025, 2026] [Bode Plotter]
Bode plot implementation for the handheld oscilloscope OWON HDS320S
Highly rewritten and modified between 01/20/2025 to 05/09/2025
Modifications were done by Bode Plotter with assistance from AI sourced from Google and Bing.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

"""

import socket
import json
import logging
import numpy as np
import multiprocessing
from multiprocessing import Process, Event
import threading
import weakref
from scipy.interpolate import UnivariateSpline
import os
import time
import random
import platform
import subprocess
import sys
import atexit


def _mpl_config_dir():
    """Return a single persistent MPLCONFIGDIR shared by all four plot windows.

    Every plot type is its own subprocess, so a per-window temp cache dir made
    each one rescan C:\\Windows\\Fonts on every run (~20s each, 4x per run).
    Sharing one persistent directory under %LOCALAPPDATA% builds the
    fontlist-v*.json once and reuses it in the MP/FFT/XY processes and later runs.
    """
    base = os.environ.get("LOCALAPPDATA") or os.path.join(
        os.path.expanduser("~"), "AppData", "Local"
    )
    cfg = os.path.join(base, "Bode-Plots", "mplconfig")
    os.makedirs(cfg, exist_ok=True)
    return cfg


def _window_state_path():
    """Return the path of the shared window-position store."""
    base = os.environ.get("LOCALAPPDATA") or os.path.join(
        os.path.expanduser("~"), "AppData", "Local"
    )
    cfg = os.path.join(base, "Bode-Plots", "mplconfig")
    os.makedirs(cfg, exist_ok=True)
    return os.path.join(cfg, "window_positions.json")


def _load_saved_geometry(kind):
    """Return (x, y, w, h) saved for `kind`, or None if unavailable."""
    try:
        import json as _json
        path = _window_state_path()
        if not os.path.isfile(path):
            return None
        with open(path, "r") as fh:
            data = _json.load(fh)
        rec = data.get(kind)
        if rec and all(k in rec for k in ("x", "y", "w", "h")):
            return int(rec["x"]), int(rec["y"]), int(rec["w"]), int(rec["h"])
    except Exception:
        pass
    return None


def _save_geometry(kind, x, y, w, h):
    """Persist the final geometry for `kind` (merged into the shared file)."""
    try:
        import json as _json
        path = _window_state_path()
        data = {}
        if os.path.isfile(path):
            try:
                with open(path, "r") as fh:
                    data = _json.load(fh)
            except Exception:
                data = {}
        if not isinstance(data, dict):
            data = {}
        data[kind] = {"x": int(x), "y": int(y), "w": int(w), "h": int(h)}
        with open(path, "w") as fh:
            _json.dump(data, fh)
    except Exception:
        pass

# NOTE: scikit-rf (skrf) is imported lazily inside initialize_smith_chart() so
# that an incompatible/unavailable skrf on the target Python (e.g. 3.14 on
# Mint 27) cannot abort the subprocess import chain before it connects to the
# app. The Smith chart background is then skipped gracefully if skrf is missing.

# --- class PlotManagerSmithChart: --- -------------------------------------------
def _separate_windows(x, y, w, h, sw, sh):
    """Shift (x, y) so this window does not overlap an already-placed window.

    Reads the shared window_positions.json (which other processes update as
    they place their windows) and, when the candidate rectangle overlaps a
    previously placed window, cascades this window down-right until clear or
    the screen edge is reached. Returns the adjusted (x, y).
    """
    try:
        import json as _json
        path = _window_state_path()
        if not os.path.isfile(path):
            return x, y
        with open(path, "r") as fh:
            data = _json.load(fh)
        if not isinstance(data, dict):
            return x, y
        placed = []
        for kind, rec in data.items():
            if isinstance(rec, dict) and all(k in rec for k in ("x", "y", "w", "h")):
                placed.append((int(rec["x"]), int(rec["y"]), int(rec["w"]), int(rec["h"])))
        step = 40
        guard = 0
        while guard < 50:
            guard += 1
            overlap = False
            for px, py, pw, ph in placed:
                if x < px + pw and x + w > px and y < py + ph and y + h > py:
                    overlap = True
                    break
            if not overlap:
                break
            x += step
            y += step
            if x + w > sw:
                x = max(0, sw - w)
            if y + h > sh:
                y = max(0, sh - h)
        return x, y
    except Exception:
        return x, y



# NOTE: scikit-rf (skrf) is imported lazily inside initialize_smith_chart() so
# that an incompatible/unavailable skrf on the target Python (e.g. 3.14 on
# Mint 27) cannot abort the subprocess import chain before it connects to the
# app. The Smith chart background is then skipped gracefully if skrf is missing.

# --- class PlotManagerSmithChart: --- -------------------------------------------
def _pick_backend():
    """Pick a matplotlib backend that is importable in this runtime.

    Priority: TkAgg (stable Tk backend), QtAgg, Qt5Agg, Agg (headless
    fallback). The Qt backends are avoided because they segfault (SIGSEGV,
    exit -11) on this Qt/OpenGL stack. The ``MPLBACKEND`` env var overrides
    this selection.
    """
    # Make a bundled tkinter (shipped in bodeplots/_tk) importable so TkAgg
    # works inside the Briefcase bundle, whose embedded Python runtime has no
    # tkinter of its own. The _tk dir sits next to this file in the bundle.
    try:
        _tk_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "_tk")
        if os.path.isdir(_tk_dir) and _tk_dir not in sys.path:
            sys.path.insert(0, _tk_dir)
    except Exception:
        pass
    forced = os.environ.get("MPLBACKEND")
    if forced:
        return forced
    # On Windows, use qtagg (same as 0.0.6 which worked).
    # On Linux, prefer TkAgg (bundled _tk), fall through to Qt/Agg.
    if sys.platform == "win32":
        return "qtagg"
    for candidate in ("TkAgg", "QtAgg", "Qt5Agg", "Agg"):
        try:
            import importlib
            importlib.import_module(
                f"matplotlib.backends.backend_{candidate.lower()}"
            )
            return candidate
        except Exception:
            continue
    return "Agg"


class PlotManagerSmithChart:
    """
    This class sets up a Matplotlib figure displaying a Smith chart, connects as a 
    client to a socket server on port 5004 (or the port defined by BASE_PORT), and 
    updates the chart with received JSON-formatted Bode plot data. The JSON data should 
    include the keys:
      - "frequency": list of frequency values in Hz,
      - "magnitude_db": list of magnitudes (in dB),
      - "phase_degrees": list of phases (in degrees).
    
    It includes robust error handling, exponential backoff for connection retries, window 
    management via PyQt, and a graceful shutdown of the socket connection.
    """

    # Class-level registry to hold instances with weak references
    _instances = weakref.WeakSet()
    _instances_lock = threading.Lock()  # For thread-safety on the registry

    def __init__(self):
        """Initialize the PlotManagerSmithChart."""
        # Set up the logger using the global logging configuration.
        self.logger = logging.getLogger(__name__)
        self.logger.info("PlotManagerSmithChart initialized.")

        # Initialize class attributes
        self.stop_event = Event()  # Event to stop the plotting process
        self.scatter_updated = False  # Flag to indicate scatter plot update
        self.plot_process = None  # Process for handling Matplotlib
        self.host = '127.0.0.1'  # Socket host
        try:
            self.base_port = int(os.getenv("BASE_PORT", 5001))
        except ValueError:
            # Optionally log the error or set a fallback base port
            self.base_port = 5001
        self.port = self.base_port + 3
        self.stop_reading = False  # Flag to control whether to stop reading from the socket
        
        # These will be set later in create_plot()
        self.ax = None

        # Register this instance in a thread-safe manner.
        with PlotManagerSmithChart._instances_lock:
            PlotManagerSmithChart._instances.add(self)

    def initialize_smith_chart(self, draw_labels=True, chart_type='z'):
        """Clear the axis and draw the Smith chart background using the specified options.
        
        Additionally, the subplot layout is adjusted so the top margin is set at 85% of the figure height.
        This prevents overlap between the title (manually positioned with y=0.95) and other chart elements.
        """
        if self.ax is not None:
            self.ax.clear()
            # Draw the Smith chart background using scikit-rf's smith plotting
            # function. Imported lazily and guarded so a missing/incompatible
            # skrf never crashes the plot process before it has connected.
            try:
                import skrf as rf  # pip install scikit-rf
                rf.plotting.smith(ax=self.ax, draw_labels=draw_labels, chart_type=chart_type)
            except Exception as e:
                self.logger.warning(f"scikit-rf Smith chart background unavailable ({e}); drawing chart without skrf.")
            self.ax.set_title('Smith Chart from Bode Plot Data with Frequency Annotations')
            # Adjust the overall subplot layout: set the top margin at 80% of the figure's height.
            fig = self.ax.get_figure()
            fig.subplots_adjust(top=0.80)

    def segment_smith_data(self, real_data, imag_data, radius=1.0):
        """
        Process data points for a Smith chart line.
        
        Parameters:
            real_data: list or array of real parts.
            imag_data: list or array of imaginary parts.
            radius: the defining radius of the Smith chart (default is 1).
            
        Returns:
            new_real: list of real parts with NaNs inserted to break segments.
            new_imag: list of imaginary parts with NaNs inserted accordingly.
        """
        if not real_data or not imag_data:
            return [], []
            
        new_real = [real_data[0]]
        new_imag = [imag_data[0]]

        def is_outside(x, y, r=radius):
            return x**2 + y**2 > r**2

        for i in range(1, len(real_data)):
            prev_out = is_outside(real_data[i-1], imag_data[i-1])
            curr_out = is_outside(real_data[i], imag_data[i])
            if prev_out or curr_out:
                new_real.append(real_data[i])
                new_imag.append(imag_data[i])
            else:
                new_real.append(np.nan)
                new_imag.append(np.nan)
                new_real.append(real_data[i])
                new_imag.append(imag_data[i])
        return new_real, new_imag
    
    def create_plot(self, stop_event, cache_dir=None):
        """
        Set up the interactive Matplotlib figure, position the window,
        connect to the socket server with retry logic, and process incoming JSON messages
        to update the Smith chart.
        """
        # Platform-specific cache directory settings
        current_os = platform.system()
        if current_os == "Windows":
            # Shared persistent cache dir: the fontlist is built once and reused
            # by the MP/FFT/XY subprocesses and by subsequent runs.
            os.environ["MPLCONFIGDIR"] = cache_dir or _mpl_config_dir()
            time.sleep(0.5)
        elif current_os == "Linux":
            # Prevent PyQt5/Qt5Agg OpenGL context conflicts on Mesa 25 / AMD GPUs
            os.environ.setdefault("QT_OPENGL", "software")
            
        # Configure Matplotlib and create the interactive figure.
        import matplotlib
        # Select a backend that is importable in this runtime. The embedded
        # Briefcase runtime lacks tkinter, so QtAgg (bundled PyQt5) is preferred;
        # TkAgg is the fallback for source/venv runs. The qtagg backend is
        # avoided entirely because it segfaults (SIGSEGV, exit -11) on this
        # Qt/OpenGL stack. Override with the MPLBACKEND env var if needed.
        matplotlib.use(_pick_backend())
        import matplotlib.pyplot as plt
        plt.ion()
        figure, self.ax = plt.subplots(figsize=(6, 6))
        # Initialize the Smith chart only once.
        self.initialize_smith_chart()
        try:
            figure.canvas.manager.set_window_title("Smith Chart from Bode Plot Data with Frequency Annotations")
        except Exception:
            pass  # Some backends lack set_window_title; not fatal
        figure.tight_layout()

        # --- Positioning with PyQt (same as before) ---
        manager = plt.get_current_fig_manager()
        desired_x, desired_y = 2060, 1400
        try:
            window = getattr(manager, 'window', None)
            # Distinguish Qt from Tk: Qt windows have frameGeometry(); Tk
            # toplevels (FigureManagerTk.window is a Tk instance) do not.
            # hasattr(manager,'window') alone is wrong because TkAgg managers
            # also expose a .window attribute (the Tk toplevel), which would
            # send Tk down the Qt path and raise AttributeError.
            if window is not None and hasattr(window, 'frameGeometry'):
                # Qt backends (qtagg/QtAgg/Qt5Agg): use Matplotlib's qt_compat
                # so we work with whichever Qt binding is installed (PyQt5/6,
                # PySide2/6) instead of hardcoding PyQt5.
                from matplotlib.backends.qt_compat import QtWidgets
                app = QtWidgets.QApplication.instance()
                if app is None:
                    app = QtWidgets.QApplication(sys.argv)
                # Windows 11 DWM ignores move() on an unrealized window and
                # snaps it back to the default cascade position. Realize the
                # window first so frameGeometry() reports true borders.
                window.show()
                QtWidgets.QApplication.processEvents()
                screen = window.screen() or app.primaryScreen()
                screen_geom = screen.availableVirtualGeometry()
                geom = window.frameGeometry()
                window_width = geom.width()
                window_height = geom.height()
                # Clamp within the virtual desktop (spans all monitors), but
                # if the desired point lies beyond it (e.g. DPI scaling makes
                # logical coords smaller), fall back to a screen-relative
                # position so the window is never pinned to the corner.
                if desired_x < screen_geom.left() or desired_x > screen_geom.right() - window_width:
                    x = max(screen_geom.left(), screen_geom.right() - window_width - 50)
                else:
                    x = max(screen_geom.left(), desired_x)
                if desired_y < screen_geom.top() or desired_y > screen_geom.bottom() - window_height:
                    y = max(screen_geom.top(), screen_geom.bottom() - window_height - 50)
                else:
                    y = max(screen_geom.top(), desired_y)
                window.move(x, y)
                QtWidgets.QApplication.processEvents()
                self.logger.info(f"Positioned Qt window at ({x}, {y}) size {window_width}x{window_height}")
            else:
                # Tk backends (TkAgg): position the Tk toplevel via the canvas's
                # Tk widget. Tk doesn't auto-resize to figsize, so we must
                # explicitly set both size and position.
                manager = plt.get_current_fig_manager()
                win = manager.window
                win.update_idletasks()
                sw = win.winfo_screenwidth()
                sh = win.winfo_screenheight()
                # Calculate window size from figure size and DPI (assume 100 DPI)
                # figsize=(6,6) -> 600x600 pixels
                win_w = int(figure.get_size_inches()[0] * 100)
                win_h = int(figure.get_size_inches()[1] * 100)
                x = max(0, min(desired_x, sw - win_w))
                y = max(0, min(desired_y, sh - win_h))
                # Restore the last user-set geometry if one was saved (a manual
                # drag becomes the new default on subsequent runs).
                saved = _load_saved_geometry("smith_chart")
                if saved is not None:
                    sx, sy, sw_w, sh_h = saved
                    if sw_w > 0 and sh_h > 0:
                        win_w, win_h = sw_w, sh_h
                    x = max(0, min(sx, sw - win_w))
                    y = max(0, min(sy, sh - win_h))
                    self.logger.info(f"Restored saved geometry for Smith Chart at ({x}, {y}) size {win_w}x{win_h}")
                win.geometry(f"{win_w}x{win_h}+{x}+{y}")
                win.update()  # Flush window positioning events to Windows
                self.logger.info(f"Positioned Tk window at ({x}, {y}) size {win_w}x{win_h}")
                # Windows 11 maps the toplevel in the event loop and re-cascades
                # it, overriding the one-shot geometry above. Re-apply the
                # position after the loop is running (Tk equivalent of Qt's
                # QTimer.singleShot) so the final move sticks.
                def _reposition():
                    try:
                        win.geometry(f"{win_w}x{win_h}+{x}+{y}")
                        win.update()
                        # Bring this window to the top of the stacking order so
                        # it is not covered by later-launched plot windows.
                        try:
                            win.lift()
                        except Exception:
                            pass
                        self.logger.info(f"Re-positioned Tk window at ({x}, {y})")
                    except Exception as re:
                        self.logger.error(f"Deferred Tk reposition failed: {re}")
                try:
                    win.after(300, _reposition)
                except Exception:
                    pass
                # Persist any manual move/resize so it becomes the new default.
                def _persist_geometry(_evt=None):
                    try:
                        _save_geometry("smith_chart", win.winfo_x(), win.winfo_y(), win.winfo_width(), win.winfo_height())
                    except Exception:
                        pass
                try:
                    win.bind("<Configure>", _persist_geometry)
                except Exception:
                    pass
        except Exception as e:
            self.logger.error(f"Error setting window geometry: {e}")

        def on_close(event):
            self.logger.info("Plot window closed by user.")
            stop_event.set()
        figure.canvas.mpl_connect('close_event', on_close)
        self.logger.info("Figure initialized and close event connected.")

        # Constants for retry logic
        MAX_RETRIES = 5
        INITIAL_RETRY_DELAY = 1  # Start with 1 second delay
        MAX_RETRY_DELAY = 16     # Maximum wait time between retries

        for attempt in range(MAX_RETRIES):
            try:
                # Attempt to connect to the server
                self.logger.info(f"Attempt {attempt + 1}: Connecting to socket server...")
                client_socket = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
                client_socket.settimeout(0.1)  # Non-blocking socket
                client_socket.connect((self.host, self.port))
                self.logger.info("Connected to socket server!")
                break  # Exit the retry loop if successful
            except socket.error as e:
                self.logger.error(f"Connection attempt {attempt + 1} failed: {e}")

                # Calculate the retry delay (exponential backoff with jitter)
                retry_delay = min(INITIAL_RETRY_DELAY * (2 ** attempt), MAX_RETRY_DELAY)
                jitter = random.uniform(0, 1)  # Add randomness to prevent synchronized retries
                retry_delay += jitter

                self.logger.info(f"Retrying in {retry_delay:.2f} seconds...")
                time.sleep(retry_delay)
        else:
            # All retries failed
            self.logger.error("Failed to connect to socket server after multiple attempts.")

        # --- Initialize Accumulators and Plot Line ---
        accumulated_real = []
        accumulated_imag = []
        accumulated_frequencies = []  # optional, if you want to accumulate frequency labels

        # Create an initial empty plot line for the accumulated data.
        line, = self.ax.plot([], [], 'b-o', label='S11 Data')
        self.ax.legend()

        buffer = ""
        last_update_time = 0  # Initialize the timestamp
        UpdateSkipCanvasCounter = 0  # Initialize the counter to 0
        update_counter = 0  # Tracks updates over time
        annotation_interval = 50  # Annotate every 50 updates
        try:
            while not stop_event.is_set():
                current_time = time.time()
                try:
                    # Receive data via socket
                    if not self.stop_reading and client_socket and client_socket.fileno() != -1:
                        chunk = client_socket.recv(2560).decode('utf-8')  # Large buffer size for efficiency
                        buffer += chunk
                    
                    # Handle "<CLOSE>" signal
                    if not self.stop_reading and "<CLOSE>" in buffer:
                        # Set flag to stop further attempts to read from the socket
                        stop_reading = True
                        self.logger.info("Received CLOSE signal from client. Processing remaining data...")

                        # Clear the buffer to avoid leftover data
                        buffer = ""
                        self.logger.info("Buffer cleared after processing all complete messages.")

                        # Send acknowledgment back to the server
                        try:
                            client_socket.sendall(b"<CLOSED>")
                            self.logger.info("Sent CLOSED acknowledgment to client.")
                        except Exception as e:
                            self.logger.error(f"Error sending acknowledgment: {e}")
                            break
                        # Close the socket gracefully
                        try:
                            if client_socket and client_socket.fileno() != -1:  # Verify socket is valid
                                self.logger.info("Shutting down socket for buffered data transmission...")
                                client_socket.shutdown(socket.SHUT_RDWR)  # Graceful shutdown for write operations
                                time.sleep(0.1)  # Allow pending operations to complete
                            else:
                                self.logger.warning("Socket is invalid or already closed. Skipping shutdown.")
                                break
                        except socket.error as e:
                            self.logger.error(f"Error during socket shutdown: {e}")
                            break
                        finally:
                            try:
                                if client_socket and client_socket.fileno() != -1:  # Verify socket is still valid
                                    client_socket.close()
                                    self.logger.info("Socket closed.")
                                else:
                                    self.logger.warning("Socket already closed. Skipping close operation.")
                            except Exception as e:
                                self.logger.error(f"Error during socket close: {e}")
                            finally:
                                client_socket = None
                                self.logger.info("Client socket set to None to mark it as unavailable.")
                        
                    # Process complete messages
                    if "<END>" in buffer:
                        raw_data, buffer = buffer.split("<END>", 1)
                        try:
                            data = json.loads(raw_data)
                            # self.logger.info("Data: %s", data)
                            # Validate essential keys.
                            if (data.get("magnitude_db") is None or 
                                data.get("frequency") is None or 
                                data.get("phase_degrees") is None):
                                self.logger.error("One or more required keys (magnitude_db, frequency, phase_degrees) are missing. Skipping this message.")
                                continue

                            frequency = np.atleast_1d(data.get("frequency"))
                            magnitude_db = np.atleast_1d(data.get("magnitude_db"))
                            phase_degrees = np.atleast_1d(data.get("phase_degrees"))
                            
                            """
                            # Log the input values to help with debugging/verification
                            self.logger.info("Input Frequency Values: %s", frequency)
                            self.logger.info("Input Magnitude (dB): %s", magnitude_db)
                            self.logger.info("Input Phase (degrees): %s", phase_degrees)
                            """
                            
                            magnitude_linear = 10 ** (magnitude_db / 20)
                            phase_radians = np.radians(phase_degrees)
                            s11 = magnitude_linear * np.exp(1j * phase_radians)
                            
                            """
                            # Log computed intermediate values
                            self.logger.info("Computed Linear Magnitude: %s", magnitude_linear)
                            self.logger.info("Computed Phase (radians): %s", phase_radians)
                            self.logger.info("Computed s11 (complex S-parameter): %s", s11)
                            """
                            
                            # --- Accumulate new data ---
                            accumulated_real.extend(s11.real.tolist())
                            accumulated_imag.extend(s11.imag.tolist())
                            accumulated_frequencies.extend(frequency.tolist())  # if needed for annotations

                            # Check if enough time has elapsed since the last update
                            if current_time - last_update_time > 0.4:
                                last_update_time = current_time  # Update the timestamp

                                # Process the accumulated data to insert breaks where
                                # both consecutive points are inside the Smith chart.
                                plot_x, plot_y = self.segment_smith_data(accumulated_real, accumulated_imag)

                                # Update the existing line with the processed data.
                                line.set_data(plot_x, plot_y)

                                # Compute the current data limits from the accumulated data.
                                data_min_real = np.min(accumulated_real)
                                data_max_real = np.max(accumulated_real)
                                data_min_imag = np.min(accumulated_imag)
                                data_max_imag = np.max(accumulated_imag)

                                # --- Define the fixed Smith Chart boundaries ---
                                SMITH_REAL_BOUND = (-1, 1)
                                SMITH_IMAG_BOUND = (-1, 1)

                                # Determine if the new points exceed the fixed boundaries.
                                update_xlim = data_min_real < SMITH_REAL_BOUND[0] or data_max_real > SMITH_REAL_BOUND[1]
                                update_ylim = data_min_imag < SMITH_IMAG_BOUND[0] or data_max_imag > SMITH_IMAG_BOUND[1]

                                if update_xlim or update_ylim:
                                    new_xlim = (
                                        data_min_real if data_min_real < SMITH_REAL_BOUND[0] else SMITH_REAL_BOUND[0],
                                        data_max_real if data_max_real > SMITH_REAL_BOUND[1] else SMITH_REAL_BOUND[1]
                                    )
                                    new_ylim = (
                                        data_min_imag if data_min_imag < SMITH_IMAG_BOUND[0] else SMITH_IMAG_BOUND[0],
                                        data_max_imag if data_max_imag > SMITH_IMAG_BOUND[1] else SMITH_IMAG_BOUND[1]
                                    )
                                else:
                                    new_xlim = SMITH_REAL_BOUND
                                    new_ylim = SMITH_IMAG_BOUND

                                # --- Add margin to leave extra space for the title and chart labels ---
                                margin_fraction = 0.1  # 10% margin; adjust as needed

                                # Compute the padding for x and y axes.
                                x_range = new_xlim[1] - new_xlim[0]
                                y_range = new_ylim[1] - new_ylim[0]
                                pad_x = x_range * margin_fraction
                                pad_y = y_range * margin_fraction

                                # Update the axes limits with the added padding.
                                self.ax.set_xlim(new_xlim[0] - pad_x, new_xlim[1] + pad_x)
                                self.ax.set_ylim(new_ylim[0] - pad_y, new_ylim[1] + pad_y)

                                
                                                                
                                """
                                # Log the accumulated results
                                self.logger.info("Accumulated Real Parts: %s", accumulated_real)
                                self.logger.info("Accumulated Imaginary Parts: %s", accumulated_imag)
                                self.logger.info("Accumulated Frequencies: %s", accumulated_frequencies)
                                """
                                
                                update_counter += 1  # Increment counter with each new data update
                                
                                if update_counter % annotation_interval == 0:  # Annotate every 50 updates
                                    step = max(30, len(accumulated_frequencies) // 60)  # Dynamically adjust step size
                                    for i, (real, imag, f) in enumerate(zip(accumulated_real, accumulated_imag, accumulated_frequencies)):
                                        if i % step == 0:  # Annotate selected points
                                            if f < 1e3:
                                                label = f"{f:.0f} Hz"
                                            elif f < 1e6:
                                                label = f"{f/1e3:.0f} kHz"
                                            else:
                                                label = f"{f/1e6:.0f} MHz"

                                            self.ax.annotate(label, xy=(real, imag),
                                                            textcoords='offset points', xytext=(15, 15),
                                                            bbox=dict(boxstyle="round,pad=0.3", edgecolor="black", facecolor="white"))

                                # Reset counter occasionally to prevent overflow
                                if update_counter > 1e6:
                                    update_counter = 0
                                    
                        except json.JSONDecodeError:
                            self.logger.error("Error decoding JSON data. Skipping this message.")
                            # Allow GUI events to process
                        
                except socket.timeout:
                    pass  # No data received, continue loop
                
                # Increment the counter each loop iteration
                UpdateSkipCanvasCounter += 1
                if self.scatter_updated or UpdateSkipCanvasCounter >= 10:
                    # Allow GUI events to process
                    figure.canvas.flush_events()
                    time.sleep(0.01)
                    self.scatter_updated = False
                    # Reset the counter after the canvas update
                    UpdateSkipCanvasCounter = 0
                            
        except Exception as e:
            self.logger.error(f"Exception in create_plot: {e}")
        finally:
            if client_socket:
                try:
                    if client_socket.fileno() != -1:
                        self.logger.info("Shutting down socket for buffered data transmission...")
                        client_socket.shutdown(socket.SHUT_WR)
                        time.sleep(0.1)
                    else:
                        self.logger.warning("Socket is already closed or invalid. Skipping shutdown.")
                except socket.error as e:
                    self.logger.error(f"Error during socket shutdown: {e}")
                finally:
                    try:
                        if client_socket.fileno() != -1:
                            client_socket.close()
                            self.logger.info("Socket closed.")
                        else:
                            self.logger.warning("Socket already closed. Skipping close.")
                    except Exception as e:
                        self.logger.error(f"Error during socket close: {e}")

            figure.canvas.flush_events()
            time.sleep(0.01)

        
    def read_output(self, process):
        """Reads and prints output line by line (process.stdout is in text mode)."""
        for line in iter(process.stdout.readline, ""):  # Use "" instead of b""
            print(line.strip())  # Simply strip without decode

    def read_stderr(self, process):
        """Drains subprocess stderr so crash tracebacks (segfaults, Qt/OpenGL
        errors, import failures) are surfaced in the log instead of being
        silently discarded."""
        try:
            for line in iter(process.stderr.readline, ""):
                self.logger.error(f"[SC subprocess stderr] {line.strip()}")
        except Exception as e:
            self.logger.error(f"[SC subprocess stderr] reader error: {e}")

    def watch_process(self, process, name):
        """Log the subprocess exit code when the plot process terminates so a
        crash (e.g. segfault -> -11) is distinguishable from a clean exit."""
        try:
            rc = process.wait()
            # 0 and -15 (SIGTERM) are clean shutdowns (the stop_event path);
            # anything else (e.g. -11 segfault) is a real crash worth ERROR-level.
            if rc in (0, -15):
                self.logger.info(f"[{name} subprocess] exited cleanly (code {rc}).")
            else:
                self.logger.error(f"[{name} subprocess] exited with code {rc} (crash/abnormal).")
        except Exception as e:
            self.logger.error(f"[{name} subprocess] watcher error: {e}")

    def start_plot_process(self):
        """
        Launch the Smith Chart plot process using subprocess.Popen on both Linux and Windows.
        This avoids inheriting DearPyGui's OpenGL context via fork() on Linux.
        """
        self.logger.info("Launching Smith Chart plot process...")
        os.environ["PLOT_TYPE"] = "SC"  # Set environment variable for Smith Chart plotting
        current_os = platform.system()

        if current_os in ("Linux", "Windows"):
            self.logger.info(f"Using subprocess for Smith Chart plotting on {current_os}.")

            # Override environment variables
            env = os.environ.copy()
            env["PLOT_TYPE"] = "SC"
            if current_os == "Linux":
                # Prevent PyQt5/Qt5Agg OpenGL context conflicts on Mesa 25 / AMD GPUs
                env.setdefault("QT_OPENGL", "software")

            # Launch the plot subprocess using the app's own entry point.
            # On Linux (Briefcase), sys.executable is the system Python (/usr/bin/python3.12),
            # NOT the app binary (/usr/bin/bodeplots). We must use "python3 -m bodeplots"
            # with PYTHONPATH pointing to the Briefcase app directories so the module
            # can be found and its __main__.py is executed with the correct arguments.
            if current_os == "Linux":
                # Build PYTHONPATH so the app module is importable, while ensuring the
                # SYSTEM matplotlib/numpy/PyQt5 take precedence over the bundled
                # app_packages copies. The bundled matplotlib (3.11.x) qtagg backend
                # segfaults intermittently on this system, so we force the system
                # matplotlib (3.6.x) by placing system dist-packages first in the path.
                # app_packages is kept LAST so skrf (and any system-missing deps) resolve.
                app_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), '..')
                sys_dist = os.path.join(sys.prefix, 'lib')
                sys_dist_packages = os.path.join(sys_dist, f'python{sys.version_info.major}.{sys.version_info.minor}', 'dist-packages')
                multiarch = os.path.join(sys_dist, 'python3', 'dist-packages')
                ordered = []
                for cand in (multiarch, sys_dist_packages):
                    if os.path.isdir(cand) and cand not in ordered:
                        ordered.append(cand)
                # Normalize app_dir (it ends in a literal "/..") before taking its
                # parent, so app_packages resolves to /usr/lib/bodeplots/app_packages.
                app_packages_dir = os.path.join(os.path.dirname(os.path.abspath(app_dir)), 'app_packages')
                # App module dir first (so `bodeplots` is importable), then the
                # bundled app_packages, then system dist-packages last. The bundled
                # app_packages MUST precede system dist-packages so the bundled
                # matplotlib/PIL (which include the TkAgg backend and PIL.ImageTk)
                # take precedence. The system PIL on some distros is built without
                # Tk support and lacks ImageTk, which makes backend_tkagg fail to
                # import ("cannot import name 'ImageTk' from 'PIL'").
                path_parts = [os.path.abspath(app_dir)]
                if os.path.isdir(app_packages_dir):
                    path_parts.append(app_packages_dir)
                path_parts.extend(ordered)
                env["PYTHONPATH"] = os.pathsep.join(path_parts)
                # Force the stable Tk backend in the subprocess. The Qt backends
                # (QtAgg/Qt5Agg/qtagg) segfault (SIGSEGV, exit -11/-6) on this
                # Qt/OpenGL stack, so MPLBACKEND=TkAgg bypasses them entirely.
                # _pick_backend() honours this override.
                env.setdefault("MPLBACKEND", "TkAgg")
                # Force PyQt5 binding and software OpenGL for stable Qt rendering.
                env.setdefault("QT_API", "pyqt5")
                # Set Qt platform plugin path so the subprocess can find libqxcb.so etc.
                # Prefer the system Qt5 platform plugins (ABI-compatible with the
                # system PyQt5/Qt libs the subprocess loads). The bundled
                # app_packages plugins were built against a newer Qt and crash
                # with "undefined symbol: _ZdlPvm, version Qt_5" on this system.
                qt_plugins_candidates = [
                    "/usr/lib/x86_64-linux-gnu/qt5/plugins/platforms",
                    "/usr/lib/qt5/plugins/platforms",
                    os.path.join(multiarch, 'PyQt5', 'Qt5', 'plugins', 'platforms'),
                    os.path.join(sys_dist_packages, 'PyQt5', 'Qt5', 'plugins', 'platforms'),
                ]
                for cand in path_parts:
                    qt_plugins_candidates.append(os.path.join(cand, 'PyQt5', 'Qt5', 'plugins', 'platforms'))
                for qt_plugins in qt_plugins_candidates:
                    if os.path.isdir(qt_plugins):
                        env["QT_QPA_PLATFORM_PLUGIN_PATH"] = qt_plugins
                        break
                cmd = [sys.executable, "-m", "bodeplots"]
            else:
                # Windows: launch the app's own bundled exe so __main__.py receives
                # the plot arguments. With Briefcase >= 0.4.8 and allow_subprocesses
                # = true, sys.executable is src/python.exe (a bare interpreter that
                # rejects --plot-type with "unknown option"), so use sys.orig_argv[0]
                # (the app exe). Fall back to sys.executable for older stubs where it
                # still pointed at the app binary.
                orig_argv = getattr(sys, "orig_argv", []) or []
                app_exe = orig_argv[0] if orig_argv else sys.executable
                if not app_exe:
                    raise RuntimeError(
                        "No app executable available (sys.orig_argv[0] and sys.executable are both empty); "
                        "ensure allow_subprocesses = true in pyproject.toml and Briefcase >= 0.4.8"
                    )
                exe_dir = os.path.dirname(app_exe)
                cmd = [app_exe]

            cmd.extend([
                "--plot-type", "SC",
                "--base-port", str(self.base_port),
            ])
            self.logger.info(f"Launching plot subprocess: {' '.join(cmd)}")

            popen_kwargs = {
                "stdout": subprocess.PIPE,
                "stderr": subprocess.PIPE,
                "env": env,
                "text": True,  # Ensure output is readable (string, not bytes)
                "start_new_session": True,  # Linux-friendly process detachment
            }
            if current_os == "Linux":
                # Set cwd to the app directory so relative paths resolve correctly
                popen_kwargs["cwd"] = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

            if current_os == "Windows":
                # Windows-only process creation flags
                popen_kwargs["creationflags"] = (
                    subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.DETACHED_PROCESS
                )
                popen_kwargs["cwd"] = exe_dir
                env.setdefault("QT_API", "pyqt5")
                # Set Qt platform plugin path so the subprocess can find qwindows.dll.
                qt_plugins_win = os.path.join(exe_dir, "app_packages", "PyQt5", "Qt5", "plugins", "platforms")
                if os.path.isdir(qt_plugins_win):
                    env["QT_QPA_PLATFORM_PLUGIN_PATH"] = qt_plugins_win
                # TkAgg fallback: if bundled _tk ships Tcl/Tk DLLs, point the
                # subprocess at them. Only override MPLBACKEND when they exist.
                _tk_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "_tk")
                if os.path.isdir(_tk_dir) and os.path.isfile(os.path.join(_tk_dir, "tcl86t.dll")):
                    env["TCL_LIBRARY"] = os.path.join(_tk_dir, "tcl8.6")
                    env["TK_LIBRARY"] = os.path.join(_tk_dir, "tk8.6")
                    _pp = env.get("PYTHONPATH", "")
                    env["PYTHONPATH"] = (_tk_dir + os.pathsep + _pp) if _pp else _tk_dir
                    env.setdefault("MPLBACKEND", "TkAgg")

            processSC = subprocess.Popen(cmd, **popen_kwargs)
            self.plot_process = processSC

            # Start a thread to capture and print output for debugging.
            thread = threading.Thread(target=self.read_output, args=(processSC,), daemon=True)
            thread.start()
            stderr_thread = threading.Thread(target=self.read_stderr, args=(processSC,), daemon=True)
            stderr_thread.start()
            watch_thread = threading.Thread(target=self.watch_process, args=(processSC, "SC"), daemon=True)
            watch_thread.start()

            def cleanupSC():
                if processSC.poll() is None:  # If process is still running
                    processSC.terminate()  # Gracefully stop
                    processSC.wait()       # Ensure proper cleanup

            atexit.register(cleanupSC)
        else:
            self.logger.error(f"Unsupported OS: {current_os}")
            raise NotImplementedError(f"OS '{current_os}' is not supported.")
    
    
    def is_running(self):
        """Check if the plot process is running."""
        return self.plot_process is not None and self.plot_process.poll() is None
    
    
    def stop_plot_process(self):
        """Stop the Smith Chart plotting process."""
        if self.plot_process and self.plot_process.poll() is None:
            self.logger.info("Stopping Smith Chart plot process...")
            try:
                self.plot_process.terminate()
                self.plot_process.wait(timeout=5)
                self.logger.info("Smith Chart plot process stopped successfully.")
            except subprocess.TimeoutExpired:
                self.logger.warning("Warning: Smith Chart plot process did not terminate within the timeout period; killing it.")
                self.plot_process.kill()
                self.plot_process.wait()
        else:
            self.logger.info("Smith Chart plot process is not running or already stopped.")
    
    
    def send_close_signal(self):
        """
        Signal the child plotting process to stop and wait for its termination.
        If the child process does not turn off in a timely manner, attempt to terminate it.
        """
        if self.plot_process is None:
            self.logger.info("Plot process is not running (None).")
            return

        if self.is_running():
            try:
                self.plot_process.terminate()
                self.plot_process.wait(timeout=2)
            except subprocess.TimeoutExpired:
                self.logger.warning("Plot process did not terminate in time; killing it.")
                self.plot_process.kill()
                self.plot_process.wait()
            except Exception as e:
                self.logger.error("Error terminating plot process: %s", e)
            self.logger.info("Plot process stopped.")
        else:
            self.logger.info("Plot process is not running.")
    
    
    @classmethod
    def get_running_instances(cls):
        """Returns a list of running PlotManagerSmithChart instances."""
        with cls._instances_lock:
            return [instance for instance in cls._instances if instance.is_running()]
# --- End class PlotManagerSmithChart:--- ---------------------------------------

