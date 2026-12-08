"""Run repeated model CLI requests in one isolated Python process.

Each request gets fresh script globals, while imported dependencies stay loaded.
The JSON-lines transport preserves the model's stdout, stderr and exit status.
"""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import traceback


class ModelWorkerError(OSError):
    """The worker process could not be started or could not complete the protocol."""


class ModelWorker:
    """A sequential model worker, started on its first request and closed by its owner."""

    def __init__(self, script):
        self.script = Path(script).resolve()
        self._process = None
        self._stderr = None
        self._closed = False

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def _start(self):
        # A file also captures startup failures without risking a full stderr pipe.
        self._stderr = tempfile.TemporaryFile(mode="w+b")
        try:
            self._process = subprocess.Popen(
                [sys.executable, "-u", "-X", "utf8", str(Path(__file__).resolve()), str(self.script)],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=self._stderr,
                text=True, encoding="utf-8", bufsize=1,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
            )
        except BaseException:
            self._stderr.close()
            self._stderr = None
            raise

    def _connection_error(self):
        self._stderr.seek(0)
        diagnostic = self._stderr.read().decode("utf-8", errors="replace").strip()
        return ModelWorkerError(f"{self.script.name} worker stopped without a response. {diagnostic}".strip())

    def run(self, parameters):
        if self._closed:
            raise ModelWorkerError(f"{self.script.name} worker is closed.")
        payload = json.dumps(parameters, allow_nan=False)
        if self._process is None:
            try:
                self._start()
            except OSError as error:
                raise ModelWorkerError(f"Could not start the {self.script.name} worker: {error}") from error
        try:
            self._process.stdin.write(payload + "\n")
            self._process.stdin.flush()
            line = self._process.stdout.readline()
        except (BrokenPipeError, OSError) as error:
            raise self._connection_error() from error
        if not line:
            raise self._connection_error()
        try:
            reply = json.loads(line)
            if (not isinstance(reply, dict) or type(reply.get("returncode")) is not int
                    or not isinstance(reply.get("stdout"), str)
                    or not isinstance(reply.get("stderr"), str)):
                raise ValueError("Invalid response fields")
        except ValueError as error:
            raise ModelWorkerError(f"{self.script.name} worker returned an invalid response.") from error
        return subprocess.CompletedProcess(
            [sys.executable, str(self.script), "--programmaticargs", payload],
            reply["returncode"], reply["stdout"], reply["stderr"],
        )

    def close(self):
        """Send EOF and reap the worker, including after an interrupted request."""
        if self._closed:
            return
        self._closed = True
        if self._process is None:
            return
        try:
            try:
                self._process.stdin.close()
            except OSError:
                pass
            try:
                self._process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self._process.kill()
                self._process.wait()
        finally:
            self._process.stdout.close()
            self._stderr.close()


def serve(script):
    """Execute the original CLI in fresh globals; retain its imported modules."""
    script = Path(script).resolve()
    sys.path.insert(0, str(script.parent))
    for line in sys.stdin:
        stdout, stderr = io.StringIO(), io.StringIO()
        returncode = 0
        previous_argv = sys.argv
        with redirect_stdout(stdout), redirect_stderr(stderr):
            try:
                parameters = json.loads(line)
                sys.argv = [str(script), "--programmaticargs", json.dumps(parameters, allow_nan=False)]
                runpy.run_path(str(script), run_name="__main__")
            except SystemExit as error:
                if isinstance(error.code, int):
                    returncode = error.code
                elif error.code is not None:
                    returncode = 1
                    print(error.code, file=sys.stderr)
            except Exception:
                returncode = 1
                traceback.print_exc()
            finally:
                sys.argv = previous_argv
        print(json.dumps({"returncode": returncode, "stdout": stdout.getvalue(),
                          "stderr": stderr.getvalue()}), flush=True)


if __name__ == "__main__":
    serve(sys.argv[1])
