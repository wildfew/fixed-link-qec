"""Render the four manuscript figures. Run python plot_figures.py with Python 3.10+.

The equations are evaluated directly, on logarithmic axes. Geometry and timing
diagrams are schematics. Figure 2 uses the counts from verification/verify_geometry.py.
No font files, packages, remote resources, or working-directory assumptions are needed.
"""
from pathlib import Path
import math
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
N = 2**20
M = math.isqrt(N)

INK, MUTED, HAIR, GRID = "#172E43", "#425B70", "#B3C4CF", "#DDE6EC"
BLUE, AMBER, TEAL, PLUM = "#0069A6", "#BD4F06", "#007563", "#765087"
ICE, SAND, MINT, LILAC = "#DCECFA", "#FBE7CF", "#D7F0E7", "#F2E8F6"
WHITE = "#FFFFFF"
FONT = "Arial,Helvetica,sans-serif"


def num(v):
    return f"{v:.3f}".rstrip("0").rstrip(".") if isinstance(v, float) else str(v)


class Drawing:
    def __init__(self, height, title, desc):
        self.root = ET.Element("svg", {"xmlns": "http://www.w3.org/2000/svg",
            "width": "1000", "height": str(height), "viewBox": f"0 0 1000 {height}",
            "role": "img", "aria-labelledby": "title desc"})
        self.el("title", id="title").text = title
        self.el("desc", id="desc").text = desc
        self.rect(0, 0, 1000, height, WHITE)

    def el(self, tag, **kw):
        return ET.SubElement(self.root, tag, {k.replace("_", "-"): num(v)
                             for k, v in kw.items() if v is not None})

    def rect(self, x, y, w, h, fill, stroke=None, width=1, r=0):
        self.el("rect", x=x, y=y, width=w, height=h, fill=fill,
                stroke=stroke, stroke_width=width, rx=r or None)

    def dot(self, x, y, r, fill, stroke=None, width=1):
        self.el("circle", cx=x, cy=y, r=r, fill=fill, stroke=stroke, stroke_width=width)

    def path(self, data, color, width=1.6, dash=None, fill="none"):
        self.el("path", d=data, stroke=color, stroke_width=width, fill=fill,
                stroke_linecap="round", stroke_linejoin="round", stroke_dasharray=dash)

    def line(self, x, y, X, Y, color=INK, width=1.6, dash=None):
        self.path(f"M{num(x)} {num(y)} L{num(X)} {num(Y)}", color, width, dash)

    def arrow(self, x, y, X, Y, color=INK, width=2, size=8):
        a = math.atan2(Y-y, X-x)
        u, v = size*math.cos(a), size*math.sin(a)
        self.line(x, y, X-u, Y-v, color, width)
        self.path(f"M{X} {Y} L{X-u-v*.47} {Y-v+u*.47} L{X-u+v*.47} {Y-v-u*.47} Z",
                  color, 1, fill=color)

    def text(self, x, y, s, size=19, anchor="middle", color=INK, bold=False, italic=False, rot=None):
        self.el("text", x=x, y=y, font_family=FONT, fill=color, font_size=size,
                text_anchor=anchor, font_weight="bold" if bold else None,
                font_style="italic" if italic else None,
                transform=f"rotate({rot} {x} {y})" if rot else None).text = s

    def title(self, x, y, s):
        self.text(x, y, s, 22, "start", bold=True)

    def power(self, x, y, exp, anchor="middle", color=INK):
        if not exp:
            self.text(x, y, "1", 18, anchor, color)
            return
        width = 10 + len(str(exp))*8
        x -= {"middle": width/2, "end": width, "start": 0}[anchor]
        self.text(x, y, "2", 18, "start", color)
        self.text(x+10, y-8, str(exp), 14, "start", color)

    def save(self, number):
        ET.indent(self.root, "  ")
        data = ET.tostring(self.root, encoding="utf-8", xml_declaration=True) + b"\n"
        ET.fromstring(data)
        path = OUT / f"figure{number}.svg"
        path.write_bytes(data)
        print(path.name, self.root.get("viewBox"), len(data), "bytes")


def grid(g, x, y, pitch, n, links, prefix=0, corner=0, guard=False):
    """A lattice, a vertical cut between columns and a disjoint matching."""
    X = lambda i: x + i*pitch
    Y = lambda j: y + j*pitch
    nodes = {p for e in links for p in e}
    assert len(nodes) == 2*len(links)
    assert all(0 <= i < n and 0 <= j < n for i, j in nodes)
    assert all(abs(a-c)+abs(b-d) > 1 for (a,b),(c,d) in links)
    if guard:
        g.rect(X(-.5), Y(-.5), pitch*prefix, pitch*n, "#E4EFF3")
    if corner:
        g.rect(X(n-corner-.5), Y(-.5), pitch*corner, pitch*corner, SAND, AMBER, 1.5)
    for i in range(n):
        g.line(X(i), y, X(i), Y(n-1), HAIR, 1.35)
        g.line(x, Y(i), X(n-1), Y(i), HAIR, 1.35)
    if prefix:
        g.line(X(prefix-.5), Y(-.54), X(prefix-.5), Y(n-.46), INK, 1.9, "5 5")
    for i in range(n):
        for j in range(n):
            front = guard and i == prefix-1
            g.dot(X(i), Y(j), 5.6 if front else (3.4 if guard else 2.7),
                  "#DB6413" if front else MUTED, WHITE if front else None, 1.3)
    for (i,j),(a,b) in links:
        # Slight bow separates an added horizontal link from the lattice row.
        path = f"M{X(i)} {Y(j)} Q{(X(i)+X(a))/2} {(Y(j)+Y(b))/2-pitch*.89} {X(a)} {Y(b)}"
        g.path(path, WHITE, 6.8)
        g.path(path, BLUE, 3.6)
        for col, row in ((i,j),(a,b)):
            g.dot(X(col), Y(row), 5.5, BLUE, WHITE, 1.3)
        if guard:
            assert i < prefix <= a
            g.dot(X(i), Y(j), 9.6, "none", AMBER, 2.6)


def axes(g, box, xlim, ylim, xticks, yticks, xlabel, ylabel):
    l, t, r, b = box
    X = lambda x: l+(r-l)*(x-xlim[0])/(xlim[1]-xlim[0])
    Y = lambda y: b-(b-t)*(y-ylim[0])/(ylim[1]-ylim[0])
    for k in xticks:
        g.line(X(k), t, X(k), b, GRID, 1.3)
        g.line(X(k), b, X(k), b+5)
        g.power(X(k), b+26, k)
    for k in yticks:
        g.line(l, Y(k), r, Y(k), GRID, 1.3)
        g.line(l-5, Y(k), l, Y(k))
        g.power(l-11, Y(k)+6, k, "end")
    g.line(l, t, l, b)
    g.line(l, b, r, b)
    g.text((l+r)/2, b+53, xlabel)
    g.text(l-59, (t+b)/2, ylabel, rot=-90)
    return X, Y


def curve(g, X, Y, x, f, color, width, dash=None):
    points = [(X(a), Y(math.log2(f(2**a)))) for a in x]
    g.path("M"+" L".join(f"{num(u)} {num(v)}" for u,v in points), color, width, dash)


def figure1():
    g = Drawing(456, "Geometry of the fault budget",
                "A swept boundary with an extra guarded endpoint, log-log plots of P and d, "
                "and a permutation broken into short moves followed by correction.")
    g.title(14, 27, "(a)  Moving cut")
    grid(g, 66, 65, 29, 8, [((1,4),(6,2))], prefix=4, guard=True)
    g.text(106, 310, "Swept", 18, color=MUTED)
    g.arrow(154, 304, 208, 304, MUTED)
    g.text(248, 310, "Advance", 18, color=MUTED)

    g.title(361, 27, "(b)  Geometric scales")
    X, Y = axes(g, (434, 54, 963, 259), (0,20), (0,20), range(0,21,5),
                range(0,21,5), "Link budget s", "Scale")
    g.line(X(10), 54, X(10), 259, MUTED, 1.9, "3 4")
    p = lambda s: min(N, M+s)
    d = lambda s: min(M, N/max(1,s))
    assert (p(M),d(M)) == (2*M,M) and (p(N),d(N)) == (N,1)
    samples = sorted([i/20 for i in range(401)] + [math.log2(N-M)])
    # The wider blue line remains visible beneath the dashes for small s.
    curve(g, X, Y, samples, p, BLUE, 5.6)
    curve(g, X, Y, [0,10,20], d, AMBER, 3.1, "10 7")
    g.text(X(10)-11, 77, "s = 1,024", 17, "end", MUTED)
    g.text(X(16.7), Y(17.8)-4, "P", 22, color=BLUE, bold=True, italic=True)
    g.text(X(16.7), Y(5.2), "d", 22, color=AMBER, bold=True, italic=True)
    g.line(14, 332, 982, 332, HAIR, 1.2)

    g.title(14, 362, "(c)  One code permutation")
    g.arrow(322, 354, 972, 354, MUTED, 1.7)
    for j, x in enumerate((20, 322, 701)):
        if j == 0:
            g.arrow(288, 408, 313, 408)
        if j == 1:
            g.text(642, 415, "· · ·", 28)
        g.rect(x, 384, 120, 49, ICE, BLUE, 1.6, 3)
        g.rect(x+120, 384, 143, 49, MINT, TEAL, 1.6, 3)
        g.text(x+60, 415, ("Move 1","Move 2","Last move")[j], 19, color=INK)
        g.text(x+191.5, 415, "Correct", 19, color=TEAL, bold=True)
    g.save(1)


def figure2():
    g = Drawing(422, "Two-sided guards for the four moving regions",
                "The 49-wire example. Guarding both wire segments at a mismatched "
                "operand leaves zero connected schedules out of 262,144.")
    g.title(14, 27, "(a)  Four regions in wire order")
    x, pitch = 102, 11
    # The residual wire is index 12. The second slot has zero capacity.
    cells = [range(12), range(24,12,-1), range(25,37), range(48,36,-1)]
    tones = [WHITE, "#005387", "#3379AC", "#005447", "#2C8074"]
    for y, label, amount in ((56,"t = 0",0), (111,"t = 1, 2",6), (166,"t = 3",12)):
        g.text(x-12, y+23, label, 18, "end")
        for j in range(49):
            g.rect(x+j*pitch, y, pitch, 32, WHITE, HAIR, .9)
        colors = [0]*49
        for k, order in enumerate(cells, 1):
            if amount:
                covered = order[:amount]
                left = x+min(covered)*pitch
                w = amount*pitch
                g.rect(left, y, w, 32, tones[k])
                for v in covered:
                    colors[v] = k
                g.text(left+w/2, y+23, str(k), 19, color=WHITE, bold=True)
                if amount == 6:
                    sign = order.step
                    edge = left+w if sign==1 else left
                    g.arrow(edge+sign*5,y+16,edge+sign*41,y+16,tones[k],2.4,8)
        assert sum(i!=j for i,j in zip(colors,colors[1:])) <= 5
        g.rect(x, y, 49*pitch, 32, "none", MUTED, 1.1)
    g.line(x+25*pitch, 46, x+25*pitch, 207, INK, 1.6, "3 4")
    for l, r, name in ((0,25,"Pair 1, 2"),(25,49,"Pair 3, 4")):
        g.text(x+(l+r)*pitch/2, 227, name, 18, color=BLUE if not l else TEAL, bold=True)

    g.title(680, 27, "(b)  Crossing gate")
    # Time runs downward. The gate inherits the right operand's region (3).
    g.line(842, 46, 842, 215, MUTED, 1.6, "4 5")
    for u, name, c in ((785, "2", BLUE), (899, "3", TEAL)):
        g.text(u, 61, name, 19, color=c, bold=True)
        g.line(u, 73, u, 206, c, 3.5)
    g.rect(761, 116, 162, 44, MINT, TEAL, 2, 3)
    g.text(842, 144, "Gate in 3", 19, color=TEAL, bold=True)
    for y in (91, 185):
        g.dot(785, y, 11, WHITE)
        for sign in (-1,1):
            g.line(777,y-8*sign,793,y+8*sign,AMBER,3.8)
    g.text(759, 97, "In", 18, "end", AMBER)
    g.text(759, 191, "Out", 18, "end", AMBER)
    g.arrow(962, 72, 962, 205, MUTED)
    g.text(962, 227, "Time", 17, color=MUTED)
    g.line(14, 246, 982, 246, HAIR, 1.2)

    g.title(14, 277, "(c)  Schedules with a surviving connection")
    g.text(977, 277, "Total   262,144", 18, "end", MUTED)
    total = 512**2
    counts = [262016,252800,0]
    assert total == 262144 and all(0 <= n <= total for n in counts)
    for j,(label,count) in enumerate(zip(("Incoming only","Outgoing only","Both segments"),counts)):
        y = 304+40*j
        g.text(180, y+7, label, 18, "end")
        g.rect(202, y-9, 646, 18, "#EDF2F5")
        if count:
            g.rect(202, y-9, 646*count/total, 18, BLUE)
        g.text(962, y+7, f"{count:,}", 19, "end", INK, True)
    g.line(202, 289, 202, 399, INK, 1.3)
    g.line(848, 289, 848, 399, HAIR, 1.3)
    g.save(2)


def figure3():
    g = Drawing(346, "Storage time and endpoint placement",
                "Log-log plot of min(N, square root of N plus s plus N/T). Two grids "
                "show the same three fixed links distributed across a cut or confined to one corner.")
    g.title(14, 27, "(a)  Storage horizon")
    X, Y = axes(g, (78, 59, 424, 273), (0,16), (10,20), range(0,17,4),
                range(10,21,2), "Storage time T (ticks)", "Budget scale")
    for p, color, dash in [(0, INK, None), (14, TEAL, "11 7"), (18, AMBER, "3 5")]:
        s = (2**p if p else 0)
        scale = lambda t: min(N, M+s+N/t)
        crossover = N / (M+s)
        assert scale(1) == N and abs(scale(crossover)-2*(M+s)) < 1e-8
        xs = sorted([i/20 for i in range(321)] + [math.log2(N/(N-M-s)), math.log2(crossover)])
        curve(g, X, Y, xs, scale, color, 3.7, dash)
        y = Y(math.log2(scale(2**16)))
        g.text(438, y+6, "s =", 18, "start", color, italic=True)
        if p:
            g.power(469, y+6, p, "start", color)
        else:
            g.text(469, y+6, "0", 18, "start", color)
    g.title(536, 27, "(b)  Three fixed links")
    left = [((1,1),(6,1)), ((0,4),(7,4)), ((2,6),(5,6))]
    right = [((5,i),(7,i)) for i in range(3)]
    assert len(left) == len(right) and all(a < 4 <= b for (a,_),(b,_) in left)
    assert all(a >= 5 and b < 3 for edge in right for a,b in edge)
    grid(g, 546, 79, 25, 8, left, prefix=4)
    grid(g, 789, 79, 25, 8, right, prefix=4, corner=3)
    for x,label in ((633.5,"Across the cut"),(876.5,"Inside the corner")):
        g.text(x, 293, label, 18)
    g.save(3)


def figure4():
    g = Drawing(398, "A pending Pauli during delayed global processing",
                "A single report initiates the classical computation. Local reports drive "
                "three correction periods. The controller responds during the third period. "
                "The final write follows that period, before the local bits are released.")
    x0, start, stop, retn, end = 141, 288, 819, 744, 958
    w = (stop-start)/3
    assert start+2*w < retn < stop < end
    g.text(14, 31, "Time", 19, "start", bold=True)
    g.arrow(78, 24, 971, 24, MUTED, 1.8)
    for y, s in ((96,"Controller"),(167,"Local bits"),(238,"Quantum")):
        g.text(15, y, s, 19, "start", bold=True)
    g.line(start, 49, start, 254, HAIR, 1.5, "4 4")
    g.line(stop, 110, stop, 254, HAIR, 1.5, "4 4")
    g.rect(start, 67, retn-start, 43, ICE, BLUE, 1.6, 3)
    g.text((start+retn)/2, 95, "Compute F from the first report", 19, color=INK)
    g.text(retn+13, 95, "Response ready", 18, "start", BLUE)
    g.dot(retn, 89, 5.5, BLUE)
    g.line(retn, 110, retn, 208, BLUE, 1.9, "4 5")
    g.arrow(retn, 119, stop, 119, BLUE, 1.8, 7)
    g.text(stop+12, 125, "Finish period", 17, "start", MUTED)
    g.line(start-19, 209, start-19, 89, BLUE, 1.9)
    g.arrow(start-19, 89, start-2, 89, BLUE, 1.9)
    g.text(start-30, 134, "Report", 17, "end", BLUE)
    g.rect(start, 141, end-start, 39, SAND, AMBER, 1.5, 3)
    g.text(561, 167, "Keep the same reference bits", 18, "middle", INK)
    g.text(684, 167, "y", 19, "start", AMBER, italic=True)
    g.text(694, 173, "0", 14, "start", AMBER)
    g.line(end, 180, end, 207, AMBER, 1.9, "3 4")
    g.text(end-10, 201, "Release", 17, "end", AMBER)
    g.dot(end, 180, 4.4, AMBER)
    g.rect(x0, 210, start-x0, 43, ICE, BLUE, 1.7, 3)
    g.text((x0+start)/2, 238, "Acquire", 19)
    for j in range(3):
        x = start+j*w
        g.arrow(x+w/2, 181, x+w/2, 208, AMBER, 1.9, 7)
        g.rect(x, 210, w, 43, MINT, TEAL, 1.7, 2)
        g.text(x+w/2, 238, f"Period {j+1}", 19, color=TEAL, bold=True)
    g.rect(stop, 210, end-stop, 43, ICE, BLUE, 1.7, 3)
    g.text((stop+end)/2, 238, "Write F†", 19)
    g.line(start+w, 257, 24, 305, HAIR, 1.5)
    g.line(start+2*w, 257, 972, 305, HAIR, 1.5)
    g.text(500, 300, "One correction period", 19, color=TEAL, bold=True)
    phases = [(22, 185, "Reset scratch"),(216, 170, "Extract"),(395, 169, "XOR with"),(573, 212, "Decode reversibly"),(794, 184, "Correct data")]
    for j,(x, length, label) in enumerate(phases):
        g.rect(x, 321, length, 46, SAND if j == 2 else MINT, AMBER if j == 2 else TEAL, 1.5, 3)
        g.text(x+length/2-(14 if j==2 else 0), 350, label, 18)
        if j == 2:
            g.text(x+length/2+30, 350, "y", 19, "start", AMBER, italic=True)
            g.text(x+length/2+40, 356, "0", 14, "start", AMBER)
    g.save(4)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    figure1()
    figure2()
    figure3()
    figure4()
