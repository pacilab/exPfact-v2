"""
Bounded, thread-safe caches for DIVE's expensive results.

Loaded runs, replicate sets, ensemble analyses and clusterings are cached so
switching views is instant. Each cache keeps only its most recently used
entries (least recently used are evicted), and a per-key lock lets two
threads that ask for the same result at once compute it once: the second
waits and then reads the first one's entry. forget(path) drops every entry
of one run folder, e.g. when it is removed from the workspace.
"""

from __future__ import annotations

import threading
from collections import OrderedDict
from typing import Any, Hashable

_REGISTRY: list["LRUCache"] = []


class LRUCache:
    """A dict-like cache holding at most *maxsize* entries."""

    def __init__(self, maxsize: int):
        self.maxsize = maxsize
        self._data: OrderedDict = OrderedDict()
        self._lock = threading.RLock()
        self._key_locks: dict[Hashable, threading.RLock] = {}
        _REGISTRY.append(self)

    def __contains__(self, key) -> bool:
        with self._lock:
            return key in self._data

    def __getitem__(self, key):
        with self._lock:
            self._data.move_to_end(key)
            return self._data[key]

    def __setitem__(self, key, value) -> None:
        with self._lock:
            self._data[key] = value
            self._data.move_to_end(key)
            while len(self._data) > self.maxsize:
                self._data.popitem(last=False)

    def __len__(self) -> int:
        with self._lock:
            return len(self._data)

    def get(self, key, default: Any = None):
        with self._lock:
            if key not in self._data:
                return default
            self._data.move_to_end(key)
            return self._data[key]

    def pop(self, key, default: Any = None):
        with self._lock:
            return self._data.pop(key, default)

    def clear(self) -> None:
        with self._lock:
            self._data.clear()

    def key_lock(self, key: Hashable) -> threading.RLock:
        """The lock that serialises computing *key* (one per key, created on demand)."""
        with self._lock:
            lock = self._key_locks.get(key)
            if lock is None:
                lock = self._key_locks[key] = threading.RLock()
            return lock

    def forget(self, path: str) -> int:
        """Drop entries whose key is *path* or a tuple starting with it; returns the count."""
        with self._lock:
            doomed = [k for k in self._data
                      if k == path or (isinstance(k, tuple) and k and k[0] == path)]
            for k in doomed:
                del self._data[k]
            return len(doomed)


def forget(path: str) -> int:
    """Drop every cached result of the run folder *path*, in all caches."""
    return sum(c.forget(path) for c in _REGISTRY)
