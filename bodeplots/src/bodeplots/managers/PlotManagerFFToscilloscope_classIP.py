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
import threading
from threading import Event
import weakref
from multiprocessing import Process, Event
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
    fontlist-v*.json once and reuses it in the MP/SC/XY processes and later runs.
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
        # Cascade down-right while overlapping any placed window.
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


# --- class PlotManager FFT oscilloscope:--- ------------------------------------------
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


class PlotManagerFFToscilloscope:
    # Class-level registry to hold instances with weak references
    _instances = weakref.WeakSet()
    _instances_lock = threading.Lock()  # For thread-safety on the registry

    def __init__(self):
        """Initialize the PlotManagerFFToscilloscope."""
        # Initialize a logger specific to this class
        self.logger = logging.getLogger(__name__)  # Inherit global logging configuration
        self.logger.info("PlotManagerFFToscilloscope initialized.")
        

        # Initialize attributes
        self.stop_event = Event()  # Event for stopping the process
        self.plot_process = None  # Plotting process
        self.scatter_updated = False  # Flag to indicate scatter plot update
        self.FFTxMax = np.array([])  # Maximum X values of the FFT as NumPy array
        self.FFTmaxVal = np.array([])  # Maximum values of the FFT as NumPy array
        self.host = '127.0.0.1'  # Socket host
        try:
            self.base_port = int(os.getenv("BASE_PORT", 5001))
        except ValueError:
            # Optionally log the error or set a fallback base port
            self.base_port = 5001
        self.port = self.base_port + 1
        self.stop_reading = False  # Flag to stop reading from the socket

        # Register the new instance in a thread-safe manner
        with PlotManagerFFToscilloscope._instances_lock:
            PlotManagerFFToscilloscope._instances.add(self)

        # Log the initialization of the class
        self.logger.info(f"PlotManagerFFToscilloscope initialized on {self.host}:{self.port}.")



    def create_plot(self, stop_event, start_decade, stop_decade, points_per_decade, cache_dir=None):
        current_os = platform.system()
        if current_os == "Windows":
            # Shared persistent cache dir: the fontlist is built once and reused
            # by the MP/SC/XY subprocesses and by subsequent runs.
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

        """Matplotlib process to receive data via sockets and render FFT/Oscilloscope plots."""
        try:
            self.logger.info("Starting FFT/Oscilloscope Plot process...")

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

        
            plt.ion()

            # Adjust figsize based on your desired overall window size.
            # For example, if you want the entire window to be ~600 pixels high at 100 DPI:
            figure, (FFT, oscilloscope) = plt.subplots(2, figsize=(14, 6))
            
            try:
                figure.canvas.manager.set_window_title("Max FFT, FFT, and Oscilloscope In/Out Plot")
            except Exception:
                pass  # Some backends lack set_window_title; not fatal

            # Configure FFT plot
            FFT.set_xlim([start_decade, stop_decade])
            FFT.set_xscale('log')
            FFT.set_title('FFT Plot')
            FFT.set_xlabel('Frequency (Hz)')
            FFT.set_ylabel('Gain (dB)')
            FFT.grid(which='both')

            # Configure oscilloscope plot
            oscilloscope.set_xlim([0, 1])  # Default time range; can be updated dynamically
            oscilloscope.set_xscale('linear')
            oscilloscope.set_title('Oscilloscope Plot')
            oscilloscope.set_xlabel('Time (s)')
            oscilloscope.set_ylabel('Voltage (V)')
            oscilloscope.grid(which='both')

            # Initialize scatter plots
            FFT_scatter = FFT.scatter([0], [0], color='blue', label='FFT Data', s=20)
            FFT_max_scatter = FFT.scatter([0], [0], color='red', label='FFT Max Data', s=20)
            oscilloscope_in_scatter = oscilloscope.scatter([0], [0], color='yellow', label='Input Data', s=20)
            oscilloscope_out_scatter = oscilloscope.scatter([0], [0], color='blue', label='Output Data', s=20)

            # Adding legend in the very left corner, outside the plot area
            FFT.legend(loc='lower left', bbox_to_anchor=(0, 0), borderaxespad=0, frameon=True)
            oscilloscope.legend(loc='lower left', bbox_to_anchor=(0, 0), borderaxespad=0, frameon=True)

            figure.tight_layout()

        except Exception as e:
            self.logger.error(f"Error initializing plots: {e}")
            return
                
        # (After creating your figure and before entering the main event loop.)
        manager = plt.get_current_fig_manager()
        # Desired initial position (these values can be any starting point)
        desired_x, desired_y = 1450, 717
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
                # figsize=(12,6) -> 1200x600 pixels
                win_w = int(figure.get_size_inches()[0] * 100)
                win_h = int(figure.get_size_inches()[1] * 100)
                x = max(0, min(desired_x, sw - win_w))
                y = max(0, min(desired_y, sh - win_h))
                # Restore the last user-set geometry if one was saved (a manual
                # drag becomes the new default on subsequent runs).
                saved = _load_saved_geometry("fft_oscilloscope")
                if saved is not None:
                    sx, sy, sw_w, sh_h = saved
                    if sw_w > 0 and sh_h > 0:
                        win_w, win_h = sw_w, sh_h
                    x = max(0, min(sx, sw - win_w))
                    y = max(0, min(sy, sh - win_h))
                    self.logger.info(f"Restored saved geometry for FFT/Oscilloscope at ({x}, {y}) size {win_w}x{win_h}")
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
                        _save_geometry("fft_oscilloscope", win.winfo_x(), win.winfo_y(), win.winfo_width(), win.winfo_height())
                    except Exception:
                        pass
                try:
                    win.bind("<Configure>", _persist_geometry)
                except Exception:
                    pass
        except Exception as e:
            self.logger.error(f"Error setting window geometry: {e}")

        # Define the close event handler
        def on_close(event):
            self.logger.info("Plot window closed by user.")
            stop_event.set()

        figure.canvas.mpl_connect('close_event', on_close)

        buffer = ""  # Buffer for incoming data
        
        last_update_time = 0  # Initialize the timestamp
        UpdateSkipCanvasCounter = 0  # Initialize the counter to 0
        # Flag to control whether to stop reading from the socket
        stop_reading = False
        
        try:
            while not stop_event.is_set():
                current_time = time.time()
                try:
                    # Receive data from the socket
                    if not stop_reading and client_socket and client_socket.fileno() != -1:
                        chunk = client_socket.recv(32768).decode('utf-8')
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

                    if "<END>" in buffer:
                        raw_data, buffer = buffer.split("<END>", 1)

                        try:
                            # Parse the received JSON data
                            data = json.loads(raw_data)
                            # self.logger.info(data)
                            received_FFTxMax = np.array(data["FFTxMax"])
                            received_FFTmaxVal = np.array(data["FFTmaxVal"])

                            self.FFTxMax = np.append(self.FFTxMax, received_FFTxMax)
                            self.FFTmaxVal = np.append(self.FFTmaxVal, received_FFTmaxVal)
                            
                            FFTx = np.array(data["FFTx"])
                            FFTy = np.array(data["FFTy"])
                            OSCxin = np.array(data["OSCxin"])
                            OSCyin = np.array(data["OSCyin"])
                            OSCxout = np.array(data["OSCxout"])
                            OSCyout = np.array(data["OSCyout"])

                            # Check if enough time has elapsed since the last update
                            if current_time - last_update_time > 0.4:
                                last_update_time = current_time  # Update the timestamp
                    
                                # Clear previous line plot to avoid duplicate labels for FFT
                                for line in FFT.get_lines():
                                    line.remove()
                                
                                # Update scatter plots
                                if self.FFTxMax.any() and self.FFTmaxVal.any():
                                    FFT_max_scatter.set_offsets(np.c_[self.FFTxMax, self.FFTmaxVal])
                                    self.scatter_updated = True

                                if FFTx.any() and FFTy.any():
                                    FFT_scatter.set_offsets(np.c_[FFTx, FFTy])
                                    self.scatter_updated = True

                                if OSCxin.any() and OSCyin.any():
                                    oscilloscope_in_scatter.set_offsets(np.c_[OSCxin, OSCyin])
                                    self.scatter_updated = True

                                if OSCxout.any() and OSCyout.any():
                                    oscilloscope_out_scatter.set_offsets(np.c_[OSCxout, OSCyout])
                                    self.scatter_updated = True

                                # Update Y-axis limits dynamically for FFT
                                if FFTy.any() and self.FFTmaxVal.any():
                                    FFTy_all = np.concatenate((FFTy, self.FFTmaxVal))
                                    if FFTy_all.size:
                                        FFT.set_ylim([min(FFTy_all) - 5, max(FFTy_all) + 5])

                                # Update Y-axis limits dynamically for Oscilloscope
                                if OSCyin.any() or OSCyout.any():
                                    oscilloscope_y_all = np.concatenate((OSCyin, OSCyout))
                                    if oscilloscope_y_all.size:
                                        padding = 0.5
                                        min_val = min(oscilloscope_y_all)
                                        max_val = max(oscilloscope_y_all)
                                        ValswingY = max(abs(int(min_val - padding)), abs(int(max_val + padding))) + 1
                                        oscilloscope.set_ylim([-ValswingY, ValswingY])

                                # Update X-axis limits dynamically for Oscilloscope
                                if OSCxin.any() or OSCxout.any():
                                    oscilloscope_x_all = np.concatenate((OSCxin, OSCxout))
                                    if oscilloscope_x_all.size:
                                        oscilloscope.set_xlim([min(oscilloscope_x_all), max(oscilloscope_x_all)])

                        except json.JSONDecodeError:
                            self.logger.error("Error decoding JSON data.")
                except socket.timeout:
                    pass

                # Handle plotting updates
                if self.scatter_updated:
                    # Clear previous lines and add spline fits
                    for line in FFT.get_lines():
                        line.remove()

                    for line in oscilloscope.get_lines():
                        line.remove()

                    # Add spline fits for FFT and Oscilloscope data
                    try:
                        if FFTx.any() and FFTy.any() and len(FFTx) >= 6:
                            try:
                                # Ensure FFTx is sorted and strictly increasing
                                sorted_indices = np.argsort(FFTx)
                                FFTx = np.array(FFTx)[sorted_indices]
                                FFTy = np.array(FFTy)[sorted_indices]
                                unique_indices = np.diff(FFTx) > 0
                                FFTx = FFTx[np.concatenate(([True], unique_indices))]
                                FFTy = FFTy[np.concatenate(([True], unique_indices))]

                                FFT_spline = UnivariateSpline(FFTx, FFTy, k=3, s=0)
                                FFT.plot(FFTx, FFT_spline(FFTx), color='blue', label='FFT Spline')
                            except Exception as e:
                                self.logger.info(f"Error in fitting spline for FFT data: {e}")

                        if self.FFTxMax.any() and self.FFTmaxVal.any() and len(self.FFTxMax) >= 6:
                            try:
                                # Ensure FFTxMax is sorted and strictly increasing
                                sorted_indices = np.argsort(self.FFTxMax)
                                self.FFTxMax = np.array(self.FFTxMax)[sorted_indices]
                                self.FFTmaxVal = np.array(self.FFTmaxVal)[sorted_indices]
                                unique_indices = np.diff(self.FFTxMax) > 0
                                self.FFTxMax = self.FFTxMax[np.concatenate(([True], unique_indices))]
                                self.FFTmaxVal = self.FFTmaxVal[np.concatenate(([True], unique_indices))]

                                FFT_max_spline = UnivariateSpline(self.FFTxMax, self.FFTmaxVal, k=3, s=0)
                                FFT.plot(self.FFTxMax, FFT_max_spline(self.FFTxMax), color='red', label='FFT Max Spline')
                            except Exception as e:
                                self.logger.info(f"Error in fitting spline for FFT max data: {e}")

                        # Clear previous line plot for the oscilloscope plot
                        for line in oscilloscope.get_lines():
                            line.remove()
                        
                        if OSCxin.any() and OSCyin.any() and len(OSCxin) >= 6:
                            oscilloscope_in_spline = UnivariateSpline(OSCxin, OSCyin, k=3, s=0)
                            oscilloscope.plot(OSCxin, oscilloscope_in_spline(OSCxin), color='yellow', label='Input Spline')

                        if OSCxout.any() and OSCyout.any() and len(OSCxout) >= 6:
                            oscilloscope_out_spline = UnivariateSpline(OSCxout, OSCyout, k=3, s=0)
                            oscilloscope.plot(OSCxout, oscilloscope_out_spline(OSCxout), color='blue', label='Output Spline')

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
            self.logger.error(f"Exception during plotting loop: {e}")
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
        silently discarded."""
        try:
            for line in iter(process.stderr.readline, ""):
                self.logger.error(f"[FFT subprocess stderr] {line.strip()}")
        except Exception as e:
            self.logger.error(f"[FFT subprocess stderr] reader error: {e}")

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
        self.logger.info("Launching FFT plot process...")
        os.environ["PLOT_TYPE"] = "FFT"  # Set environment variable for FFT plotting
        current_os = platform.system()

        if current_os in ("Linux", "Windows"):
            self.logger.info(f"Using subprocess for FFT plotting on {current_os}.")

            # Override env with environment variables
            env = os.environ.copy()
            env["PLOT_TYPE"] = "FFT"  # Pass environment variable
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
                "--plot-type", "FFT",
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
                # TkAgg fallback: if bundled _tk ships Tcl/Tk DLLs, point the
                # subprocess at them. Only override MPLBACKEND when they exist.
                _tk_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "_tk")
                if os.path.isdir(_tk_dir) and os.path.isfile(os.path.join(_tk_dir, "tcl86t.dll")):
                    env["TCL_LIBRARY"] = os.path.join(_tk_dir, "tcl8.6")
                    env["TK_LIBRARY"] = os.path.join(_tk_dir, "tk8.6")
                    _pp = env.get("PYTHONPATH", "")
                    env["PYTHONPATH"] = (_tk_dir + os.pathsep + _pp) if _pp else _tk_dir
                    env.setdefault("MPLBACKEND", "TkAgg")

            processFFT = subprocess.Popen(cmd, **popen_kwargs)
            self.plot_process = processFFT

            # Capture and print any outputs/errors for debugging
            thread = threading.Thread(target=self.read_output, args=(processFFT,), daemon=True)
            thread.start()
            stderr_thread = threading.Thread(target=self.read_stderr, args=(processFFT,), daemon=True)
            stderr_thread.start()
            watch_thread = threading.Thread(target=self.watch_process, args=(processFFT, "FFT"), daemon=True)
            watch_thread.start()

            def cleanupFFT():
                if processFFT.poll() is None:  # If process is still running
                    processFFT.terminate()  # Gracefully stop
                    processFFT.wait()  # Ensure full cleanup

            atexit.register(cleanupFFT)

        else:
            self.logger.error(f"Unsupported OS: {current_os}")
            raise NotImplementedError(f"OS '{current_os}' is not supported.")
        
    def set_data_point(self, conn, new_FFTxMax, new_FFTmaxVal):
        """Send new FFT max data points via socket."""
        try:
            payload = json.dumps({
                "FFTxMax": new_FFTxMax,
                "FFTmaxVal": new_FFTmaxVal
            })
            conn.sendall(payload.encode('utf-8'))
            conn.sendall(b"<END>")
        except Exception as e:
            self.logger.error(f"Error sending data point to FFT Oscilloscope: {e}")

    def set_full_data(self, conn, FFTx, FFTy, OSCxin, OSCyin, OSCxout, OSCyout):
        """Send the full dataset via socket."""
        try:
            payload = json.dumps({
                "FFTxMax": self.FFTxMax,  # Keep accumulating FFT max data
                "FFTmaxVal": self.FFTmaxVal,
                "FFTx": FFTx,
                "FFTy": FFTy,
                "OSCxin": OSCxin,
                "OSCyin": OSCyin,
                "OSCxout": OSCxout,
                "OSCyout": OSCyout
            })
            conn.sendall(payload.encode('utf-8'))
            conn.sendall(b"<END>")
        except Exception as e:
            self.logger.error(f"Error sending full dataset to FFT Oscilloscope: {e}")

    def is_running(self):
        return self.plot_process is not None and self.plot_process.poll() is None

    def stop_plot_process(self, timeout=5):
        """Stop the plotting process."""
        if self.plot_process and self.plot_process.poll() is None:
            self.logger.info("Stopping XY plot process...")
            try:
                self.plot_process.terminate()
                self.plot_process.wait(timeout=timeout)
                self.logger.info("XY plot process stopped successfully!")
            except subprocess.TimeoutExpired:
                self.logger.warning("Warning: XY plot process did not terminate within the timeout period; killing it.")
                self.plot_process.kill()
                self.plot_process.wait()
        else:
            self.logger.info("XY plot process is not running or already stopped.")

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
        """Returns a list of running PlotManagerFFToscilloscope instances."""
        with cls._instances_lock:
            return [instance for instance in cls._instances if instance.is_running()]
# --- End class PlotManager FFT oscilloscope:--- --------------------------------------

