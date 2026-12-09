"""64-Maze Blitz solver: bit-parallel BFS with a corridor fallback.

Each maze becomes one Python big integer with one bit per cell (stride
C+1, the newline column acting as a wall that stops left/right wrap).
One BFS layer is four shifts and an AND against the unseen-open mask,
all executed in C on ~14k-bit integers for a 120x120 maze, so a layer
costs a handful of big-int operations instead of a per-cell loop.
Layers run four at a time between checks for the exit.

Parsing is also C-speed: bytes.translate maps '#' and '\\n' to 0 and
everything else to 1, int.from_bytes lifts that to an integer with the
open bits at positions 8k, and three mask/shift stages pack them to
one bit per cell (2 bits per 16, 4 per 32, 8 per 64, then a strided
byte slice gathers the packed bytes).

Bit-parallel layers cost the same however thin the frontier is, so a
maze whose shortest path is a long thin corridor (serpentine, perfect
maze) would need thousands of layers. When the search is already deep
and the frontier has shrunk to a few cells, the solver switches to a
per-cell BFS from the frontier, or -- for a frontier of at most two
cells, the signature of a single corridor -- to Dijkstra over junction
cells (degree != 2), walking each corridor between junctions with
C-speed bytes.find run jumps. Both continuations are exact: they
search the still-unseen cells from the current frontier distance.
"""

import heapq
import os
import sys

# '#' (35) and '\n' (10) -> 0, every other byte -> 1.
_TABLE = bytes(0 if i in (35, 10) else 1 for i in range(256))

# Packing/spreading masks, cached by chunk length.
_MASKS = {}
_XMASKS = {}


def _masks(n):
    m = _MASKS.get(n)
    if m is None:
        m = (
            int.from_bytes((b"\x03\x00" * (n // 2 + 1))[:n], "little"),
            int.from_bytes((b"\x0f\x00\x00\x00" * (n // 4 + 1))[:n], "little"),
            int.from_bytes(((b"\xff" + b"\x00" * 7) * (n // 8 + 1))[:n], "little"),
        )
        _MASKS[n] = m
    return m


def _xmasks(n):
    m = _XMASKS.get(n)
    if m is None:
        m = (
            int.from_bytes((b"\x01\x01" * (n // 2 + 1))[:n], "little"),
            int.from_bytes((b"\x03\x00\x03\x00" * (n // 4 + 1))[:n], "little"),
            int.from_bytes(
                ((b"\x0f\x00\x00\x00\x0f\x00\x00\x00") * (n // 8 + 1))[:n], "little"
            ),
        )
        _XMASKS[n] = m
    return m


def _pack(chunk):
    """Maze bytes -> int with one open bit per cell (stride C+1)."""
    n = len(chunk)
    x = int.from_bytes(chunk.translate(_TABLE), "little")
    m1, m2, m3 = _masks(n)
    x = (x | (x >> 7)) & m1
    x = (x | (x >> 14)) & m2
    x = (x | (x >> 28)) & m3
    return int.from_bytes(x.to_bytes(n, "little")[::8], "little")


def _expand(bits, n):
    """Packed one-bit-per-cell int -> bytes of 0/1 of length n."""
    buf = bytearray(n)
    buf[::8] = bits.to_bytes((n + 7) // 8, "little")
    x = int.from_bytes(bytes(buf), "little")
    m1, m2, m3 = _xmasks(n)
    x = (x | (x << 28)) & m3
    x = (x | (x << 14)) & m2
    x = (x | (x << 7)) & m1
    return x.to_bytes(n, "little")


def _cell_bfs(unseen, frontier, e, w, n, dist):
    """Per-cell BFS over unseen cells from the frontier cells."""
    grid = bytearray(w + 1) + bytearray(_expand(unseen, n)) + bytearray(w + 1)
    off = w + 1
    queue = []
    f = frontier
    while f:
        b = f & -f
        queue.append(b.bit_length() - 1 + off)
        f ^= b
    target = e + off
    head = 0
    while head < len(queue):
        end = len(queue)
        dist += 1
        while head < end:
            p = queue[head]
            head += 1
            nb = p + 1
            if grid[nb]:
                if nb == target:
                    return dist
                grid[nb] = 0
                queue.append(nb)
            nb = p - 1
            if grid[nb]:
                if nb == target:
                    return dist
                grid[nb] = 0
                queue.append(nb)
            nb = p + w
            if grid[nb]:
                if nb == target:
                    return dist
                grid[nb] = 0
                queue.append(nb)
            nb = p - w
            if grid[nb]:
                if nb == target:
                    return dist
                grid[nb] = 0
                queue.append(nb)
    return -1


def _junction_dijkstra(open_bits, unseen, frontier, e, w, n, dist):
    """Dijkstra over junction cells, corridors walked with run jumps."""
    left = (open_bits << 1) & open_bits
    right = (open_bits >> 1) & open_bits
    up = (open_bits << w) & open_bits
    down = (open_bits >> w) & open_bits
    deg2 = (
        (left & right & ~up & ~down)
        | (left & up & ~right & ~down)
        | (left & down & ~right & ~up)
        | (right & up & ~left & ~down)
        | (right & down & ~left & ~up)
        | (up & down & ~left & ~right)
    ) & open_bits
    junc = ((open_bits ^ deg2) & unseen) | (1 << e)
    pad = b"\x00" * (w + 1)
    open_b = pad + _expand(unseen, n) + pad
    junc_b = pad + _expand(junc, n) + pad
    off = w + 1
    target = e + off
    best = {}
    heap = []
    f = frontier
    while f:
        b = f & -f
        p = b.bit_length() - 1 + off
        f ^= b
        best[p] = dist
        heap.append((dist, p))
    heapq.heapify(heap)
    while heap:
        d, p = heapq.heappop(heap)
        if d != best.get(p):
            continue
        if p == target:
            return d
        for step in (1, -1, w, -w):
            cur = p + step
            if not open_b[cur]:
                continue
            steps = 1
            came = -step
            while not junc_b[cur]:
                nxt = cur - came
                if open_b[nxt]:
                    if came == -1:  # moving right: jump the straight run
                        wall = open_b.find(0, cur)
                        jn = junc_b.find(1, cur + 1)
                        if 0 <= jn < wall:
                            steps += jn - cur
                            cur = jn
                            break
                        steps += wall - 1 - cur
                        cur = wall - 1
                    elif came == 1:  # moving left
                        wall = open_b.rfind(0, 0, cur)
                        jn = junc_b.rfind(1, 0, cur)
                        if jn > wall:
                            steps += cur - jn
                            cur = jn
                            break
                        steps += cur - wall - 1
                        cur = wall + 1
                    else:
                        steps += 1
                        cur = nxt
                    continue
                # Straight is blocked: a non-junction cell has at most
                # one other open neighbour (the turn), or none (dead end).
                moved = False
                for opt in (w, -w) if came in (1, -1) else (1, -1):
                    nb = cur + opt
                    if open_b[nb]:
                        steps += 1
                        came = -opt
                        cur = nb
                        moved = True
                        break
                if not moved:
                    cur = -1
                    break
            if cur < 0:
                continue
            nd = d + steps
            if nd < best.get(cur, 1 << 60):
                best[cur] = nd
                heapq.heappush(heap, (nd, cur))
    return -1


def solve(data):
    pack = _pack
    cell_bfs = _cell_bfs
    junction_dijkstra = _junction_dijkstra
    if not data:
        return b""
    if data.find(b"\r", 0, 200) >= 0:
        data = data.replace(b"\r\n", b"\n")
    nl = data.find(b"\n")
    if nl < 0:
        return b""
    t = int(data[:nl])
    pos = nl + 1
    out = []
    append = out.append
    for _ in range(t):
        while pos < len(data) and data[pos] == 10:
            pos += 1
        nl = data.find(b"\n", pos)
        head = data[pos:nl].split()
        r = int(head[0])
        c = int(head[1])
        pos = nl + 1
        w = c + 1
        n = r * w
        chunk = data[pos:pos + n]
        pos += n
        s = chunk.find(b"S")
        e = chunk.find(b"E")
        open_bits = pack(chunk)
        frontier = 1 << s
        ebit = 1 << e
        unseen = open_bits ^ frontier
        dist = 0
        ans = -1
        while frontier:
            saved_f, saved_u = frontier, unseen
            frontier = (
                (frontier << 1) | (frontier >> 1)
                | (frontier << w) | (frontier >> w)
            ) & unseen
            unseen ^= frontier
            frontier = (
                (frontier << 1) | (frontier >> 1)
                | (frontier << w) | (frontier >> w)
            ) & unseen
            unseen ^= frontier
            frontier = (
                (frontier << 1) | (frontier >> 1)
                | (frontier << w) | (frontier >> w)
            ) & unseen
            unseen ^= frontier
            frontier = (
                (frontier << 1) | (frontier >> 1)
                | (frontier << w) | (frontier >> w)
            ) & unseen
            unseen ^= frontier
            dist += 4
            if not unseen & ebit:
                # Exit was reached inside this block (or is unreachable
                # and the frontier died): replay it layer by layer.
                frontier, unseen = saved_f, saved_u
                dist -= 4
                while frontier:
                    dist += 1
                    frontier = (
                        (frontier << 1) | (frontier >> 1)
                        | (frontier << w) | (frontier >> w)
                    ) & unseen
                    if frontier & ebit:
                        ans = dist
                        break
                    unseen ^= frontier
                break
            if not frontier:
                break
            if dist >= 128 and (dist & 63) == 0:
                cells = frontier.bit_count()
                if cells <= 8:
                    if cells <= 2:
                        ans = junction_dijkstra(
                            open_bits, unseen, frontier, e, w, len(chunk), dist
                        )
                    else:
                        ans = cell_bfs(unseen, frontier, e, w, len(chunk), dist)
                    break
        append(str(ans))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
