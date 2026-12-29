"""Bound independent reads of the small, immutable gene index during large exports."""

import threading
from urllib.parse import parse_qsl
import finder400

# A short lookup must not queue behind clients receiving multi-MB workbooks.
# Keep a separate cap for the read, release it before writing the response.
_slots = threading.BoundedSemaphore(2)
_cold = threading.Lock()


def endpoint(h, u, quality, reply):
    if u.path != finder400.PREFIX + "results.json":
        return finder400.endpoint(h, u, quality)
    if h.command != "GET":
        return h.send(405, "Use GET.")
    try:
        if len(u.query) > 260 or u.fragment:
            raise ValueError
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=1)
        if not args or args[0][0] != "gene":
            raise ValueError
        if not _slots.acquire(timeout=1):
            return h.send(503, "Index busy. Try again.")
        try:
            if not finder400.matrices.cache_info().currsize:
                with _cold:
                    finder400.matrices()
            d = finder400.query(args[0][1])
        finally:
            _slots.release()
        return reply(h, d)
    except LookupError:
        return h.send(404, "No measurements in these series.")
    except ValueError:
        return h.send(400, "Enter one gene symbol.")
    except OSError as e:
        if isinstance(e, ConnectionError):
            raise
        return h.send(503, "Study index unavailable.")


def server_patch(src, once):
    return once(
        src,
        "    import finder400\n    return finder400.endpoint(self,u,quality252)",
        "    import quick404\n    return quick404.endpoint(self,u,quality252,respond333)",
    )


def build(out):
    return {}
