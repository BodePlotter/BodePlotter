"""

© 2025, 2026 by Bode Plotter

MIT License

Copyright (c) [2025, 2026] [Bode Plotter]
Bode plot implementation for the handheld oscilloscope OWON HDS320S
Highly rewritten and modified between 01/20/2025 to 05/04/2025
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
# import matplotlib.pyplot as plt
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
import tempfile


def _mpl_config_dir():
    """Return a single persistent MPLCONFIGDIR shared by all four plot windows.

    Every plot type is its own subprocess, so a per-window temp cache dir made
    each one rescan C:\\Windows\\Fonts on every run (a fontlist rebuild cost
    ~20s each, 4x per measurement run). Sharing one persistent directory under
    %LOCALAPPDATA% means the fontlist-v*.json is built once and reused by the
    other three processes and by all later runs.
    """
    base = os.environ.get("LOCALAPPDATA") or os.path.join(
        os.path.expanduser("~"), "AppData", "Local"
    )
    cfg = os.path.join(base, "Bode-Plots", "mplconfig")
    os.makedirs(cfg, exist_ok=True)
    return cfg


def _window_state_path():
    """Return the path of the shared window-position store.

    All four plot windows are separate processes, so they persist their last
    geometry to one JSON file under %LOCALAPPDATA%\\Bode-Plots. On the next run
    each window restores its saved position/size instead of the hard-coded
    default, so a manual drag becomes the new layout.
    """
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


# --- class PlotManager Magnitude Phase:--- -------------------------------------------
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


class PlotManagerMagnitudePhase:
    # Class-level registry to hold instances with weak references
    _instances = weakref.WeakSet()
    _instances_lock = threading.Lock()  # For thread-safety on the registry

    def __init__(self):
        """Initialize the PlotManagerMagnitudePhase."""
        # Set up the logger using the global logging configuration.
        self.logger = logging.getLogger(__name__)
        self.logger.info("PlotManagerMagnitudePhase initialized.")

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
        self.port = self.base_port
        self.stop_reading = False  # Flag to control whether to stop reading from the socket

        # Initialize variables as numpy arrays
        self.gain_X = np.array([])  # Store all gain X data
        self.gain_Y = np.array([])  # Store all gain Y data
        self.phase_X = np.array([])  # Store all phase X data
        self.phase_Y = np.array([])  # Store all phase Y data

        # Persistent spline Line2D artists, created once on the first valid fit.
        # set_data() reuses them instead of remove()+plot() churn each sweep.
        self.mag_spline_line = None
        self.phase_spline_line = None

        # Register the new instance in a thread-safe manner
        with PlotManagerMagnitudePhase._instances_lock:
            PlotManagerMagnitudePhase._instances.add(self)
            
    def sort_gain_data(self):
        """Sort gain_X and gain_Y together while maintaining their relationship."""
        if self.gain_X.size > 0 and self.gain_Y.size > 0:  # Ensure non-empty arrays
            sorted_indices = np.argsort(self.gain_X)  # Sort based on gain_X
            self.gain_X = self.gain_X[sorted_indices]
            self.gain_Y = self.gain_Y[sorted_indices]

    def sort_phase_data(self):
        """Sort phase_X and phase_Y together while maintaining their relationship."""
        if self.phase_X.size > 0 and self.phase_Y.size > 0:  # Ensure non-empty arrays
            sorted_indices = np.argsort(self.phase_X)  # Sort based on phase_X
            self.phase_X = self.phase_X[sorted_indices]
            self.phase_Y = self.phase_Y[sorted_indices]

    def perform_outlier_detection(self, phase_X, phase_Y, window_size=12, threshold=10):
        """Detect and filter outliers based on local deviation."""
        filtered_indices = []
        for i in range(phase_Y.size):
            start = max(0, i - window_size)
            end = min(phase_Y.size, i + window_size + 1)
            neighbors = np.concatenate([phase_Y[start:i], phase_Y[i + 1:end]])

            if neighbors.size > 0:
                local_median = np.median(neighbors)
                if abs(phase_Y[i] - local_median) <= threshold:
                    filtered_indices.append(i)

        return phase_X[filtered_indices], phase_Y[filtered_indices]

    def create_plot(self, stop_event, start_decade, stop_decade, points_per_decade, cache_dir=None):
        current_os = platform.system()
        if current_os == "Windows":
            # Shared persistent cache dir: the fontlist is built once and reused
            # by the FFT/SC/XY subprocesses and by subsequent runs.
            os.environ["MPLCONFIGDIR"] = cache_dir or _mpl_config_dir()
            time.sleep(0.5)  # Short wait to ensure directory is ready 
        elif current_os == "Linux":
            # Prevent PyQt5/Qt5Agg OpenGL context conflicts on Mesa 25 / AMD GPUs
            os.environ.setdefault("QT_OPENGL", "software")
            
        # Import Matplotlib
        import matplotlib
        # Select a backend that is importable in this runtime. The embedded
        # Briefcase runtime lacks tkinter, so QtAgg (bundled PyQt5) is preferred;
        # TkAgg is the fallback for source/venv runs. The qtagg backend is
        # avoided entirely because it segfaults (SIGSEGV, exit -11) on this
        # Qt/OpenGL stack. Override with the MPLBACKEND env var if needed.
        matplotlib.use(_pick_backend())
        import matplotlib.pyplot as plt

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

        # Configure Matplotlib settings
        plt.ion()
         
        # Adjust figsize based on your desired overall window size.
        # For example, if you want the entire window to be ~600 pixels high at 100 DPI:
        figure, (magnitude, phase) = plt.subplots(2, figsize=(14, 8))

        try:
            figure.canvas.manager.set_window_title("Magnitude / Phase Bode Plot")
        except Exception:
            pass  # Some backends lack set_window_title; not fatal

        # Configure magnitude plot
        magnitude.set_xlim([start_decade, stop_decade])
        magnitude.set_xscale('log')
        magnitude.set_title('Magnitude Bode Plot')
        magnitude.set_xlabel('Frequency (Hz)')
        magnitude.set_ylabel('Gain (dB)')
        magnitude.grid(which='both')

        # Configure phase plot
        phase.set_xlim([start_decade, stop_decade])
        phase.set_xscale('log')
        phase.set_title('Phase Bode Plot')
        phase.set_xlabel('Frequency (Hz)')
        phase.set_ylabel('Phase (Degrees)')
        phase.set_ylim([-200, 200])  # Fixed y-axis range for phase
        phase.grid(which='both')

        # Initialize scatter plots
        magnitude_scatter = magnitude.scatter([], [], color='red', label='Raw Data', s=20)
        phase_scatter = phase.scatter([], [], color='orange', label='Raw Data', s=20)

        figure.tight_layout()

        # (After creating your figure and before entering the main event loop.)
        manager = plt.get_current_fig_manager()
        # Desired initial position (these values can be any starting point)
        desired_x, desired_y = 1450, 10
        try:
            window = getattr(manager, 'window', None)
            # Distinguish Qt from Tk: Qt windows have frameGeometry(); Tk
            # toplevels (FigureManagerTk.window is a Tk instance) do not.
            # Using hasattr(manager,'window') alone is wrong because TkAgg
            # managers also expose a .window attribute (the Tk toplevel),
            # which would send Tk down the Qt path and raise AttributeError.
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
                # Tk backends (TkAgg): position the Tk toplevel via manager.window
                # Tk widget. Tk doesn't auto-resize to figsize, so we must
                # explicitly set both size and position.
                manager = plt.get_current_fig_manager()
                win = manager.window
                win.update_idletasks()
                sw = win.winfo_screenwidth()
                sh = win.winfo_screenheight()
                # Calculate window size from figure size and DPI (assume 100 DPI)
                # figsize=(12,6) -> 1200x600 pixels
                win_w = int(figure.get_size_inches()[0] * 100)
                win_h = int(figure.get_size_inches()[1] * 100)
                x = max(0, min(desired_x, sw - win_w))
                y = max(0, min(desired_y, sh - win_h))
                # Restore the last user-set geometry if one was saved (a manual
                # drag becomes the new default on subsequent runs).
                saved = _load_saved_geometry("magnitude_phase")
                if saved is not None:
                    sx, sy, sw_w, sh_h = saved
                    if sw_w > 0 and sh_h > 0:
                        win_w, win_h = sw_w, sh_h
                    x = max(0, min(sx, sw - win_w))
                    y = max(0, min(sy, sh - win_h))
                    self.logger.info(f"Restored saved geometry for Magnitude/Phase at ({x}, {y}) size {win_w}x{win_h}")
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
                        self.logger.info(f"Re-positioned Tk window at ({x}, {y})")
                    except Exception as re:
                        self.logger.error(f"Deferred Tk reposition failed: {re}")
                try:
                    win.after(150, _reposition)
                except Exception:
                    pass
                # Persist any manual move/resize so it becomes the new default.
                def _persist_geometry(_evt=None):
                    try:
                        _save_geometry("magnitude_phase", win.winfo_x(), win.winfo_y(), win.winfo_width(), win.winfo_height())
                    except Exception:
                        pass
                try:
                    win.bind("<Configure>", _persist_geometry)
                except Exception:
                    pass
        except Exception as e:
            self.logger.error(f"Error setting window geometry: {e}")

        # Handle window close event
        def on_close(event):
            self.logger.info("Plot window closed by user.")
            stop_event.set()

        figure.canvas.mpl_connect('close_event', on_close)
        self.logger.info("Figure initialized and close event connected.")

        # Data buffer
        buffer = ""
        
        last_update_time = 0  # Initialize the timestamp
        UpdateSkipCanvasCounter = 0  # Initialize the counter to 0
        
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
                            # Parse the received JSON data
                            data = json.loads(raw_data)

                            # Insert new gain data and sort
                            self.gain_X = np.append(self.gain_X, data["gain_X"])
                            self.gain_Y = np.append(self.gain_Y, data["gain_Y"])
                            self.sort_gain_data()

                            # Insert new phase data and sort
                            self.phase_X = np.append(self.phase_X, data["phase_X"])
                            self.phase_Y = np.append(self.phase_Y, data["phase_Y"])
                            self.sort_phase_data()
                            
                        except json.JSONDecodeError:
                            self.logger.error("Error decoding JSON data. Skipping this message.")

                except socket.timeout:
                    pass  # No data received, continue loop

                # Check if enough time has elapsed since the last update
                if current_time - last_update_time > 0.4:
                    last_update_time = current_time  # Update the timestamp
                    # Update scatter plots
                    try:
                        if self.gain_X.size == self.gain_Y.size:
                            magnitude_scatter.set_offsets(np.c_[self.gain_X, self.gain_Y])
                        if self.phase_X.size == self.phase_Y.size:
                            phase_scatter.set_offsets(np.c_[self.phase_X, self.phase_Y])
                        self.scatter_updated = True
                    except Exception as e:
                        self.logger.error(f"Error updating scatter plots: {e}")

                    # Update Y-axis limits dynamically
                    if self.gain_Y.size > 0:
                        magnitude.set_ylim([np.min(self.gain_Y) - 5, np.max(self.gain_Y) + 5])
                    if self.phase_Y.size > 0:
                        phase.set_ylim([np.min(self.phase_Y) - 5, np.max(self.phase_Y) + 5])
                    if self.scatter_updated:
                        try:
                            # Spline fitting for Magnitude
                            if self.gain_X.size >= 4:
                                magnitude_spline = UnivariateSpline(self.gain_X, self.gain_Y, k=3, s=0)
                                x_fit = self.gain_X
                                y_fit = magnitude_spline(self.gain_X)
                                if self.mag_spline_line is None:
                                    (self.mag_spline_line,) = magnitude.plot(
                                        x_fit, y_fit, color='blue', label='Magnitude Spline')
                                else:
                                    self.mag_spline_line.set_data(x_fit, y_fit)
                                    self.mag_spline_line.set_visible(True)
                            else:
                                self.logger.warning("Insufficient points for Magnitude Spline. Skipping fit.")

                            # Spline fitting for Phase
                            if self.phase_X.size >= 4:
                                filtered_phase_X, filtered_phase_Y = self.perform_outlier_detection(
                                    self.phase_X, self.phase_Y
                                )
                                if filtered_phase_X.size >= 4:
                                    phase_spline = UnivariateSpline(filtered_phase_X, filtered_phase_Y, k=3, s=0)
                                    x_fit = filtered_phase_X
                                    y_fit = phase_spline(filtered_phase_X)
                                    if self.phase_spline_line is None:
                                        (self.phase_spline_line,) = phase.plot(
                                            x_fit, y_fit, color='blue', label='Phase Spline')
                                    else:
                                        self.phase_spline_line.set_data(x_fit, y_fit)
                                        self.phase_spline_line.set_visible(True)
                            else:
                                self.logger.warning("Insufficient points for Phase Spline. Skipping fit.")
                        except Exception as e:
                            self.logger.error(f"Error fitting splines: {e}")
                            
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
            # Ensure buffered data is sent before closing the socket
            if client_socket:  # Check if socket is initialized
                try:
                    if client_socket.fileno() != -1:  # Ensure socket is valid
                        self.logger.info("Shutting down socket for buffered data transmission...")
                        client_socket.shutdown(socket.SHUT_WR)  # Graceful shutdown for write operations
                        time.sleep(0.1)  # Allow any pending data to flush
                    else:
                        self.logger.warning("Socket is already closed or invalid. Skipping shutdown.")
                except socket.error as e:
                    self.logger.error(f"Error during socket shutdown: {e}")
                finally:
                    try:
                        if client_socket.fileno() != -1:  # Ensure socket is still valid before closing
                            client_socket.close()  # Fully close the socket
                            self.logger.info("Socket closed.")
                        else:
                            self.logger.warning("Socket already closed. Skipping close.")
                    except Exception as e:
                        self.logger.error(f"Error during socket close: {e}")
                        
        # Allow GUI events to process
        figure.canvas.flush_events()
        time.sleep(0.01)
        
    def read_output(self, process):
        """Reads and prints output line by line without decoding."""
        for line in iter(process.stdout.readline, ""):  # Use "" instead of b""
            print(line.strip())  # Simply strip without decode

    def read_stderr(self, process):
        """Drains subprocess stderr so crash tracebacks (segfaults, Qt/OpenGL
        errors, import failures) are surfaced in the log instead of being
        silently discarded. Without this, a crashing plot process only shows
        up as 'Connection reset by peer' / 'Broken pipe' on the app side."""
        try:
            for line in iter(process.stderr.readline, ""):
                self.logger.error(f"[MP subprocess stderr] {line.strip()}")
        except Exception as e:
            self.logger.error(f"[MP subprocess stderr] reader error: {e}")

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
            
    def start_plot_process(self, start_decade, stop_decade, points_per_decade):
        self.logger.info("Launching Magnitude/Phase (MP) plot process...")
        os.environ["PLOT_TYPE"] = "MP"  # Set environment variable for MP plotting
        current_os = platform.system()

        if current_os in ("Linux", "Windows"):
            self.logger.info(f"Using subprocess for MP plotting on {current_os}.")

            # Override env with environment variables
            env = os.environ.copy()
            env["PLOT_TYPE"] = "MP"  # Pass environment variable
            if current_os == "Linux":
                # Prevent PyQt5/Qt5Agg OpenGL context conflicts on Mesa 25 / AMD GPUs
                env.setdefault("QT_OPENGL", "software")

            # Launch the plot subprocess using the app's own entry point.
            # On Linux (Briefcase), sys.executable is set to /usr/bin/python3.12 by the
            # bootstrap binary (see main.c), so we use "python3 -m bodeplots" with
            # PYTHONPATH pointing to the Briefcase app directories. We also must set
            # QT_QPA_PLATFORM_PLUGIN_PATH so Qt can find its platform plugins in
            # app_packages/PyQt5/Qt5/plugins/platforms.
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
                # Prefer the Debian/Ubuntu multiarch dist-packages if present.
                multiarch = os.path.join(sys_dist, f'python3', 'dist-packages')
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
                "--plot-type", "MP",
                "--start-decade", str(start_decade),
                "--stop-decade", str(stop_decade),
                "--points-per-decade", str(points_per_decade),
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
                # TkAgg fallback: if the bundled _tk dir ships Tcl/Tk DLLs and
                # data, point the subprocess at them so TkAgg can load. The
                # embeddable runtime strips tkinter, so _tk must carry its own
                # tcl86t.dll / tk86t.dll / _tkinter.pyd / tcl/ + tk/ data.
                # Only override MPLBACKEND to TkAgg when those files exist.
                _tk_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "_tk")
                if os.path.isdir(_tk_dir) and os.path.isfile(os.path.join(_tk_dir, "tcl86t.dll")):
                    env["TCL_LIBRARY"] = os.path.join(_tk_dir, "tcl8.6")
                    env["TK_LIBRARY"] = os.path.join(_tk_dir, "tk8.6")
                    # _tkinter.pyd lives in _tk; make it importable and let the
                    # loader find its DLLs (Windows DLL search ignores sys.path).
                    _pp = env.get("PYTHONPATH", "")
                    env["PYTHONPATH"] = (_tk_dir + os.pathsep + _pp) if _pp else _tk_dir
                    env.setdefault("MPLBACKEND", "TkAgg")

            processMP = subprocess.Popen(cmd, **popen_kwargs)
            self.plot_process = processMP

            # Capture and print any outputs/errors for debugging
            thread = threading.Thread(target=self.read_output, args=(processMP,), daemon=True)
            thread.start()
            # Drain stderr so crash tracebacks are logged, and watch the exit
            # code so a segfault (-11) is distinguishable from a clean exit.
            stderr_thread = threading.Thread(target=self.read_stderr, args=(processMP,), daemon=True)
            stderr_thread.start()
            watch_thread = threading.Thread(target=self.watch_process, args=(processMP, "MP"), daemon=True)
            watch_thread.start()

            def cleanupMP():
                if processMP.poll() is None:  # If process is still running
                    processMP.terminate()  # Gracefully stop
                    processMP.wait()  # Ensure full cleanup

            atexit.register(cleanupMP)

        else:
            self.logger.error(f"Unsupported OS: {current_os}")
            raise NotImplementedError(f"OS '{current_os}' is not supported.")


    def is_running(self):
        return self.plot_process is not None and self.plot_process.poll() is None

    def stop_plot_process(self):
        """Stop the plotting process."""
        if self.plot_process and self.plot_process.poll() is None:
            self.logger.info("Stopping Magnitude/Phase plot process...")
            try:
                self.plot_process.terminate()
                self.plot_process.wait(timeout=5)
                self.logger.info("Magnitude/Phase plot process stopped successfully.")
            except subprocess.TimeoutExpired:
                self.logger.warning("Warning: Magnitude/Phase plot process did not terminate within the timeout period; killing it.")
                self.plot_process.kill()
                self.plot_process.wait()
        else:
            self.logger.info("Magnitude/Phase plot process is not running or already stopped.")

    def send_close_signal(self):
        # If there's no process, report and return.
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
        """Returns a list of running PlotManagerMagnitudePhase instances."""
        with cls._instances_lock:
            return [instance for instance in cls._instances if instance.is_running()]
# --- End class PlotManager Magnitude Phase:--- ---------------------------------------

