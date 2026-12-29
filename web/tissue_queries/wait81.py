"""Generated from research context. Keep existing validation and connection limits."""

import json
from research66 import MAX_QUERY, validate, blocked, CAPACITY, LOG
from threading import BoundedSemaphore
from types import MethodType

queue = BoundedSemaphore(3)


def reserve():
    if CAPACITY.acquire(False):
        return True
    if not queue.acquire(False):
        return False
    try:
        return CAPACITY.acquire(timeout=0.9)
    finally:
        queue.release()


def install(agent):
    agent.post = MethodType(post, agent)


def post(self, h):
    h.close_connection = True
    if not self.old.local(h):
        return h.send(403, "Local requests only")
    if h.headers.get_content_type() != "application/json" or h.headers.get("Transfer-Encoding"):
        return h.send(415, "JSON required")
    sent = False

    def emit(data):
        nonlocal sent
        data = (json.dumps(data, ensure_ascii=False, allow_nan=False) + "\n").encode()
        if not sent:
            h.send_response(200)
            h.send_header("Content-Type", "application/x-ndjson; charset=UTF-8")
            h.send_header("Cache-Control", "no-store")
            h.send_header("X-Accel-Buffering", "no")
            h.send_header("X-Content-Type-Options", "nosniff")
            h.send_header("Connection", "close")
            h.end_headers()
            sent = True
        h.wfile.write(data)
        h.wfile.flush()

    try:
        n = int(h.headers.get("Content-Length", 0))
        if not 1 <= n <= 384 * 1024:
            return h.send(413, "Invalid length")
        h.connection.settimeout(8)
        data = json.loads(h.rfile.read(n))
        if not isinstance(data, dict) or set(data) - {"question", "online", "history", "chart"}:
            raise ValueError
        q = data["question"]
        online = data.get("online", False)
        if (
            not isinstance(q, str)
            or not q.strip()
            or len(q) > MAX_QUERY
            or "\x00" in q
            or not isinstance(online, bool)
        ):
            raise ValueError
        q.encode("utf-8")
        history = validate(data.get("history", []), blocked)
        if not reserve():
            return h.send(429, "All research slots are in use. Please try again shortly.")
        try:
            if h.headers.get("Accept") == "application/x-ndjson":
                result = self.run(q.strip(), online, emit, history, chart=data.get("chart"))
                return emit(dict(phase="final", data=result))
            return h.js(self.run(q.strip(), online, history=history, chart=data.get("chart")))
        finally:
            CAPACITY.release()
    except (BrokenPipeError, TimeoutError, ConnectionResetError):
        pass
    except (ValueError, KeyError, TypeError, RecursionError):
        return None if sent else h.send(400, "Check the research question.")
    except Exception as exc:
        LOG.warning("research service failure (%s)", type(exc).__name__)
        return None if sent else h.send(503, "Research service unavailable.")
