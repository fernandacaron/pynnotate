"""Short-lived, query-specific checkpoints. Never store credentials or Python objects."""
import hashlib
import json
import sqlite3
import time
from pathlib import Path


class Checkpoint:
    def __init__(self, folder, request):
        digest = hashlib.sha256(json.dumps(request, sort_keys=True).encode()).hexdigest()
        self.path = Path(folder) / (".pynnotate-" + digest + ".sqlite")
        self.db = sqlite3.connect(self.path)
        self.db.execute("CREATE TABLE IF NOT EXISTS batches (offset INTEGER PRIMARY KEY, data TEXT)")
        stamp = self.read(-2)
        if not stamp or time.time() - float(stamp) > 14400:
            self.db.execute("DELETE FROM batches")
            self.write(-2, str(time.time()))

    def read(self, offset):
        row = self.db.execute("SELECT data FROM batches WHERE offset=?", (offset,)).fetchone()
        return row[0] if row else None

    def write(self, offset, data):
        with self.db:
            self.db.execute("INSERT OR REPLACE INTO batches VALUES (?,?)", (offset, data))

    def close(self, complete=False):
        self.db.close()
        if complete:
            self.path.unlink(missing_ok=True)


def saved_history(folder, query):
    digest = hashlib.sha256(json.dumps([query, 500], sort_keys=True).encode()).hexdigest()
    path = Path(folder) / (".pynnotate-" + digest + ".sqlite")
    if path.is_file():
        checkpoint = Checkpoint(folder, [query, 500])
        try:
            data = checkpoint.read(-1)
            return tuple(json.loads(data)) if data else None
        finally:
            checkpoint.close()
