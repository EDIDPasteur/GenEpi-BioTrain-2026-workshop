"""Minimal Newick utilities (no external dependencies) for the RAxML-NG tutorial.

Supports: branch lengths, internal-node labels (support values), multifurcations.
"""


class Node:
    def __init__(self, name=None, length=0.0, label=None):
        self.name = name          # leaf name (None for internal nodes)
        self.length = length      # length of the branch above this node
        self.label = label        # internal-node label (e.g. support value)
        self.children = []
        self.parent = None

    def is_leaf(self):
        return not self.children

    def leaves(self):
        if self.is_leaf():
            return [self]
        out = []
        for c in self.children:
            out.extend(c.leaves())
        return out

    def leaf_names(self):
        return [l.name for l in self.leaves()]

    def traverse(self):
        """Pre-order traversal."""
        yield self
        for c in self.children:
            yield from c.traverse()


def parse_newick(text):
    text = text.strip()
    if text.endswith(";"):
        text = text[:-1]
    pos = 0

    def parse_label_and_length():
        nonlocal pos
        start = pos
        while pos < len(text) and text[pos] not in ",();":
            pos += 1
        token = text[start:pos]
        label, length = token, 0.0
        if ":" in token:
            label, l = token.split(":", 1)
            length = float(l) if l else 0.0
        return label, length

    def parse_subtree():
        nonlocal pos
        node = Node()
        if text[pos] == "(":
            pos += 1
            while True:
                child = parse_subtree()
                child.parent = node
                node.children.append(child)
                if text[pos] == ",":
                    pos += 1
                    continue
                if text[pos] == ")":
                    pos += 1
                    break
            label, length = parse_label_and_length()
            node.label = label or None
            node.length = length
        else:
            label, length = parse_label_and_length()
            node.name = label
            node.length = length
        return node

    return parse_subtree()


def read_tree(path):
    with open(path) as fh:
        return parse_newick(fh.read())


def splits(root, all_leaves=None):
    """Return {split: node} for every non-trivial bipartition.

    A split is a frozenset of leaf names, normalised to the side that does NOT
    contain the alphabetically first leaf, so it is independent of rooting.
    """
    if all_leaves is None:
        all_leaves = frozenset(root.leaf_names())
    ref = min(all_leaves)
    out = {}
    for node in root.traverse():
        if node is root or node.is_leaf():
            continue
        side = frozenset(node.leaf_names())
        if ref in side:
            side = all_leaves - side
        if 1 < len(side) < len(all_leaves) - 1:
            out[side] = node
    return out


def reroot_on_leaf(root, leaf_name):
    """Return a new rooted tree with the root on the branch above `leaf_name`."""
    # Build an undirected graph
    adj = {}

    def add_edge(a, b, length):
        adj.setdefault(id(a), []).append((b, length))
        adj.setdefault(id(b), []).append((a, length))

    nodes = {}
    for n in root.traverse():
        nodes[id(n)] = n
        for c in n.children:
            add_edge(n, c, c.length)

    leaf = next(n for n in root.traverse() if n.name == leaf_name)
    (nbr, length), = adj[id(leaf)]

    def build(cur, came_from, blen):
        new = Node(name=cur.name, length=blen, label=cur.label)
        for (nxt, l) in adj.get(id(cur), []):
            if came_from is not None and nxt is came_from:
                continue
            child = build(nxt, cur, l)
            child.parent = new
            new.children.append(child)
        # A degree-2 node (old root) is suppressed
        if len(new.children) == 1 and not cur.is_leaf():
            only = new.children[0]
            only.length += new.length
            only.parent = None
            return only
        return new

    new_root = Node()
    a = Node(name=leaf.name, length=length / 2)
    b = build(nbr, leaf, length / 2)
    for c in (a, b):
        c.parent = new_root
        new_root.children.append(c)
    # NOTE: internal labels are copied as-is and are NOT valid after rerooting
    # (supports belong to branches); look supports up by split instead.
    return new_root


def to_newick(node):
    if node.is_leaf():
        return f"{node.name}:{node.length:.6f}"
    inner = ",".join(to_newick(c) for c in node.children)
    lab = node.label or ""
    return f"({inner}){lab}:{node.length:.6f}"


def prune_to(root, keep):
    """Return a copy of the tree restricted to the leaves in `keep`.

    Unary nodes are suppressed (their branch lengths are summed); internal
    labels of suppressed nodes are dropped.
    """
    def rec(node):
        if node.is_leaf():
            return Node(name=node.name, length=node.length) if node.name in keep else None
        kids = [k for k in (rec(c) for c in node.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            kids[0].length += node.length
            return kids[0]
        new = Node(length=node.length, label=node.label)
        for k in kids:
            k.parent = new
            new.children.append(k)
        return new

    new_root = rec(root)
    new_root.parent = None
    return new_root
