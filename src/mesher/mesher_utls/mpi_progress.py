"""Parent-side progress for mesh preparation and MPI jobs. The monitor never calls MPI."""

import os
from pathlib import Path
import sys
import tempfile
import threading
import time


# Flush per-worker messages only in debug mode so ordinary runs can show a single stage progress
# display.
def debug_log(options, message):
    if options.get('mesher_debug', False):
        print(message, flush=True)


def complete_task(options):
    """Called by a worker only after its mesh and metadata have been written."""
    path = options.get('_mpi_progress_file')
    if path:
        try:
            Path(path).touch()
        except OSError:
            # Losing a progress marker must not turn a valid mesh into a failed
            # job. A successful launcher return still confirms final completion.
            pass


def report_phase(options, message):
    """Let the parent display a long merge's current operation between completions."""
    path = options.get('_mpi_phase_file')
    if path:
        # A single worker owns this file. Replace it atomically so a heartbeat
        # sees a complete message even if it coincides with a phase change.
        target = Path(path)
        scratch = target.with_suffix('.tmp')
        try:
            scratch.write_text(message, encoding='utf-8')
            os.replace(scratch, target)
        except OSError:
            pass  # A display failure must not invalidate a mesh.


class StepProgress:
    """Time a local operation, optionally counting completed batches in their natural units.

    The caller updates one counter after each batch. A separate clock keeps the
    display alive even during a slow filesystem operation. Only the CLI opts in
    to preparation output because many MPI workers also use the same helpers.
    """

    def __init__(self, label, total=None, unit='', *, stream=None, debug=False, enabled=True):
        self.label = label
        self.total = total
        self.unit = unit
        self.enabled = enabled
        self.stream = sys.stdout if stream is None else stream
        self.interactive = enabled and self.stream.isatty() and not debug
        self.completed = 0
        self._last_line_length = 0
        self._last_update = None

    def __enter__(self):
        if not self.enabled:
            return self
        self._stop = threading.Event()
        self._started = time.monotonic()
        self._render(force=True)
        self._thread = threading.Thread(target=self._monitor, name='mesher-progress', daemon=True)
        self._thread.start()
        return self

    def _count(self):
        """Local counts are updated directly. MPI stages poll worker markers here."""

    def _detail(self):
        return ''

    # A terminal can overwrite its last line. A batch log needs occasional newline-delimited
    # updates that remain readable after a long run.
    def _render(self, force=False, state=None):
        now = time.monotonic()
        # PBS/redirected output gets start/end lines and a 30-second heartbeat;
        # a terminal refreshes one line. Debug output must not fight a live bar.
        interval = 1 if self.interactive else 30
        if not force and self._last_update is not None and now-self._last_update < interval:
            return
        elapsed = int(max(0, now-self._started))
        hours, remainder = divmod(elapsed, 3600)
        minutes, seconds = divmod(remainder, 60)
        duration = f'{hours:02d}:{minutes:02d}:{seconds:02d}'
        line = self.label
        if self.total is not None:
            # Snapshot once so the live bar and count refer to the same batch.
            done, total = self.completed, self.total
            line += ': '
            if self.interactive:
                filled = 20*done//total if total else 20
                line += '[' + '#' * filled + '-' * (20-filled) + '] '
            line += f'{done:,}/{total:,} {self.unit}' if self.unit else f'{done}/{total}'
        line += f' | elapsed {duration}'
        if state:
            line += f' | {state}'
        else:
            line += self._detail()
        if self.interactive:
            self.stream.write('\r' + line.ljust(self._last_line_length) + ('\n' if state else ''))
        else:
            self.stream.write(line + '\n')
        self.stream.flush()
        self._last_line_length = len(line)
        self._last_update = now

    # Keep timing and output off the hot path, including the per-vertex GDAL loop.
    def _monitor(self):
        while not self._stop.wait(1):
            try:
                self._count()
                self._render()
            except OSError:
                # Progress is optional; a display/filesystem hiccup must not
                # interrupt meshing or replace the actual MPI error.
                return

    def __exit__(self, exc_type, exc, traceback):
        if not self.enabled:
            return
        self._stop.set()
        self._thread.join()
        try:
            if exc_type is None:
                # Successful launcher return confirms all work even if shared
                # filesystem caches lag. On failure keep the actual count.
                self.completed = self.total
            else:
                self._count()
            self._render(force=True, state='complete' if exc_type is None else 'failed')
        except OSError:
            pass


class StageProgress(StepProgress):
    """Count fresh completion markers from this MPI launch on shared storage."""

    def __init__(self, tasks, label, directory=None, stream=None, debug=False, show_phase=False):
        # Assign run-specific marker paths to copies so the caller can reuse its tasks.
        self.tasks = [dict(task) for task in tasks]
        super().__init__(label, len(self.tasks), stream=sys.stderr if stream is None else stream,
                         debug=debug)
        self.root = directory or os.getcwd()
        self.show_phase = show_phase and len(self.tasks) == 1
        self.phase_path = None

    def __enter__(self):
        # A resumed stage must count only tasks scheduled in this invocation.
        self._temporary = tempfile.TemporaryDirectory(prefix='.mesher-progress-', dir=self.root)
        self.directory = Path(self._temporary.name).resolve()
        for i, task in enumerate(self.tasks):
            task['_mpi_progress_file'] = str(self.directory / f'{i}.done')
        if self.show_phase:
            # Thousands of concurrent pairs already advance the task count.
            # Only a lone merge needs a second signal on shared storage.
            self.phase_path = self.directory / 'merge.phase'
            self.tasks[0]['_mpi_phase_file'] = str(self.phase_path)
        return super().__enter__()

    def _count(self):
        with os.scandir(self.directory) as entries:
            self.completed = sum(entry.name.endswith('.done') for entry in entries)

    def _detail(self):
        if self.phase_path and self.completed < self.total:
            try:
                return ' | ' + self.phase_path.read_text(encoding='utf-8')
            except OSError:
                pass  # The worker may still be starting or publishing its first phase.
        return ''

    def __exit__(self, exc_type, exc, traceback):
        try:
            # Stop polling before removing the directory, including on launcher failure.
            super().__exit__(exc_type, exc, traceback)
        finally:
            self._temporary.cleanup()
