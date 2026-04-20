from collections import deque, defaultdict

# ============================================================
# Waltz-style endpoint symbols
#   '+'   convex
#   '-'   concave
#   'in'  occluding boundary arrow into the junction
#   'out' occluding boundary arrow away from the junction
#
# A vertex labeling is a tuple of endpoint symbols, one per
# incident edge, in the SAME order as the edge list for that
# vertex.
# ============================================================

DEG2_PATTERNS = [
    ("+", "+"),
    ("-", "-"),
    ("in", "out"),
    ("out", "in"),
]

# A loose demo catalog for degree-3 junctions.
# This is enough to demonstrate filtering on the exact network.
DEG3_PATTERNS = [
    ("+", "+", "+"),
    ("-", "-", "-"),
    ("+", "+", "-"),
    ("-", "-", "+"),
    ("+", "-", "+"),
    ("-", "+", "-"),
    ("in", "out", "out"),
    ("out", "in", "in"),
    ("out", "in", "out"),
    ("in", "out", "in"),
]

COMPATIBLE = {
    ("+", "+"),
    ("-", "-"),
    ("in", "out"),
    ("out", "in"),
}

def endpoint_compatible(a, b):
    return (a, b) in COMPATIBLE


class Vertex:
    def __init__(self, name, edges):
        self.name = name
        self.edges = edges[:]   # local edge order matters
        if len(edges) == 2:
            self.domain = DEG2_PATTERNS[:]
        elif len(edges) == 3:
            self.domain = DEG3_PATTERNS[:]
        else:
            raise ValueError(f"{name}: only degree 2 or 3 used in this demo")

    def __repr__(self):
        return f"Vertex({self.name}, edges={self.edges}, domain={self.domain})"


class WaltzNetwork:
    def __init__(self):
        self.vertices = {}
        self.edge_to_vertices = defaultdict(list)

    def add_vertex(self, name, edges):
        v = Vertex(name, edges)
        self.vertices[name] = v
        for i, e in enumerate(edges):
            self.edge_to_vertices[e].append((name, i))

    def constrain_vertex_to_edge_symbol(self, vertex_name, edge_name, symbol):
        """
        Keep only those labelings where this vertex assigns 'symbol'
        to the specified incident edge.
        """
        v = self.vertices[vertex_name]
        idx = v.edges.index(edge_name)
        v.domain = [lab for lab in v.domain if lab[idx] == symbol]

    def constrain_vertex_to_allowed_patterns(self, vertex_name, allowed):
        allowed = set(allowed)
        v = self.vertices[vertex_name]
        v.domain = [lab for lab in v.domain if lab in allowed]

    def neighbors(self, vertex_name):
        out = []
        v = self.vertices[vertex_name]
        for e in v.edges:
            ends = self.edge_to_vertices[e]
            if len(ends) == 2:
                (a, _), (b, _) = ends
                other = b if a == vertex_name else a
                out.append((other, e))
        return out

    def revise(self, xi_name, xj_name, shared_edge):
        xi = self.vertices[xi_name]
        xj = self.vertices[xj_name]

        i = xi.edges.index(shared_edge)
        j = xj.edges.index(shared_edge)

        revised = False
        new_domain = []

        for lab_i in xi.domain:
            ok = False
            for lab_j in xj.domain:
                if endpoint_compatible(lab_i[i], lab_j[j]):
                    ok = True
                    break
            if ok:
                new_domain.append(lab_i)
            else:
                revised = True

        xi.domain = new_domain
        return revised

    def ac3(self):
        q = deque()

        for edge, ends in self.edge_to_vertices.items():
            if len(ends) == 2:
                (a, _), (b, _) = ends
                q.append((a, b, edge))
                q.append((b, a, edge))

        while q:
            xi, xj, edge = q.popleft()
            if self.revise(xi, xj, edge):
                if not self.vertices[xi].domain:
                    return False
                for xk, edge2 in self.neighbors(xi):
                    if xk != xj:
                        q.append((xk, xi, edge2))
        return True

    def print_domains(self, title):
        print("\n" + title)
        print("=" * len(title))
        for name in sorted(self.vertices):
            v = self.vertices[name]
            print(f"{name:>2}: edges={v.edges}")
            print(f"    domain size={len(v.domain)}")
            print(f"    {v.domain}")

    def print_network(self):
        print("\nNetwork")
        print("=======")
        for edge, ends in sorted(self.edge_to_vertices.items()):
            if len(ends) == 2:
                (a, _), (b, _) = ends
                print(f"{edge:>8}: {a} -- {b}")
            else:
                print(f"{edge:>8}: BAD EDGE ENDPOINT COUNT = {ends}")


def build_figure_network():
    """
    Hand-entered network for the drawing.

    Left block: A, B, C, A', B', C'
    Cylinder:   H, I, J, K
    Right block: D', D, E, F, F', G', G
    """
    net = WaltzNetwork()

    # ---------------------------
    # Left block
    # ---------------------------
    net.add_vertex("A",   ["AB", "AAp"])
    net.add_vertex("B",   ["BA", "BBp", "BC"])
    net.add_vertex("C",   ["CB", "CCp"])

    # These sit on the left cylinder side
    net.add_vertex("Ap",  ["ApA", "ApBp", "ApJ"])
    net.add_vertex("Bp",  ["BpB", "BpCp", "BpAp"])
    net.add_vertex("Cp",  ["CpC", "CpH", "CpBp"])

    # ---------------------------
    # Cylinder outer boundary
    # ---------------------------
    net.add_vertex("H",   ["HCp", "HI"])
    net.add_vertex("I",   ["IH", "IFp"])

    net.add_vertex("J",   ["JAp", "JK"])
    net.add_vertex("K",   ["KDp", "KJ"])

    # ---------------------------
    # Right side points on cylinder / block interface
    # ---------------------------
    net.add_vertex("Fp",  ["FpI", "FpGp", "FpF"])
    net.add_vertex("Gp",  ["GpFp", "GpDp", "GpG"])
    net.add_vertex("Dp",  ["DpGp", "DpK", "DpD"])

    # ---------------------------
    # Right block
    # ---------------------------
    net.add_vertex("F",   ["FFp", "FG"])
    net.add_vertex("G",   ["GF", "GD", "GGp"])
    net.add_vertex("D",   ["DG", "DE", "DDp"])
    net.add_vertex("E",   ["ED", "EF"])

    return net


def apply_some_demo_evidence(net):
    """
    Add a FEW unary constraints inspired by the labels shown
    in the figure, just so filtering has something to do.

    These are demo assumptions, not a full exact transcription
    of every bracket in the image.
    """

    # Top cylinder rim H-I is marked as concave in the figure,
    # so force '-' at both ends.
    net.constrain_vertex_to_edge_symbol("H", "HI", "-")
    net.constrain_vertex_to_edge_symbol("I", "IH", "-")

    # Mid left and mid right horizontal block edges are often
    # shown as convex in the drawing.
    net.constrain_vertex_to_edge_symbol("B",  "BBp", "+")
    net.constrain_vertex_to_edge_symbol("F",  "FFp", "+")
    net.constrain_vertex_to_edge_symbol("G",  "GF",  "+")

    # Bottom right front edge often shown as concave / hidden
    # relation in these interpretations; use '-' at D on DE.
    net.constrain_vertex_to_edge_symbol("D", "DE", "-")

    # Keep a couple of interface vertices from using all patterns.
    net.constrain_vertex_to_allowed_patterns("Bp", [
        ("+", "+", "-"),
        ("-", "-", "+"),
        ("out", "in", "out"),
        ("in", "out", "in"),
    ])

    net.constrain_vertex_to_allowed_patterns("Gp", [
        ("+", "+", "-"),
        ("-", "-", "+"),
        ("out", "in", "out"),
        ("in", "out", "in"),
    ])


if __name__ == "__main__":
    net = build_figure_network()

    net.print_network()
    net.print_domains("Initial domains")

    apply_some_demo_evidence(net)
    net.print_domains("After adding demo evidence")

    ok = net.ac3()

    if ok:
        net.print_domains("After AC-3 filtering")
    else:
        print("\nNo consistent interpretation survived.")
