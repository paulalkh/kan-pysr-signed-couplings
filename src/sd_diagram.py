"""
sd_diagram.py — Stock-flow-auxiliary graph construction and visualization
for System Dynamics representation of inferred equations.

For each variable:
  - add a stock node
  - expand its derivative equation into terms; each term becomes a flow node
    (inflow if positive, outflow if negative)
  - if a term appears in multiple equations, add an auxiliary node connecting
    the corresponding flows (Odum-style shared-flow representation)

Two graph constructors are provided:
  build_sd_graph         — static, equation-derived (stocks + flows + auxiliaries)
  build_dynamic_sd_graph — KAN-derived, polarity inferred from sign trajectories;
                           supports phase-restricted windows
"""

import networkx as nx
import numpy as np
import sympy as sp
from sympy import expand
from collections import deque

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

import config


# ── Term-polarity helpers (used by build_sd_graph) ───────────

def get_term_signature(term):
    """Canonical sign-free form of a term (negative → flipped positive)."""
    if term.could_extract_minus_sign():
        return -term
    return term


def find_polarity(expanded):
    """Tag each term in an expanded sympy expression with its sign."""
    terms_pol = []
    for term in expanded.args:
        if term.could_extract_minus_sign():
            terms_pol.append((term, '-'))
        else:
            terms_pol.append((term, '+'))
    return terms_pol


# ── Static SD graph (equation-derived) ───────────────────────

def build_sd_graph(var_names, equations):
    """Build the stock-flow-auxiliary graph from symbolic equations."""
    G = nx.DiGraph()

    # Stock nodes
    for var in var_names:
        G.add_node(var, type='stock', equation=None)

    # Flow nodes and stock↔flow edges
    for var, expr in equations.items():
        terms_pol = find_polarity(expand(expr))

        for i, (term, polarity) in enumerate(terms_pol):
            flow_name = f"{var}_flow_{i}"
            G.add_node(flow_name, type='flow', equation=str(term), polarity=polarity)

            if polarity == '+':
                # inflow: flow → stock
                G.add_edge(flow_name, var, polarity='+')
            else:
                # outflow: stock → flow
                G.add_edge(var, flow_name, polarity='-')

    # Auxiliary nodes for shared flows
    flow_nodes = [(n, d) for n, d in G.nodes(data=True) if d['type'] == 'flow']
    for i, (name_i, data_i) in enumerate(flow_nodes):
        for j, (name_j, data_j) in enumerate(flow_nodes):
            if i >= j:
                continue
            term_i = sp.sympify(data_i['equation'])
            term_j = sp.sympify(data_j['equation'])
            if get_term_signature(term_i) == get_term_signature(term_j):
                aux_name = f"aux_{str(get_term_signature(term_i))}"
                G.add_node(aux_name, type='auxiliary',
                           equation=str(get_term_signature(term_i)))
                G.add_edge(aux_name, name_i, polarity=data_i['polarity'])
                G.add_edge(aux_name, name_j, polarity=data_j['polarity'])

    return G


# ── Coupling classification ──────────────────────────────────

def classify_couplings(kan_signs, equations, variable_names):
    """Classify each coupling as direct / indirect / unresolved / absent using
    KAN sign + SD-graph BFS reachability over the symbolic equations."""
    n_vars = len(variable_names)
    x_symbols = [sp.Symbol(f'x{i}') for i in range(n_vars)]

    # Adjacency: does x_j appear directly in equation_i?
    adj = np.zeros((n_vars, n_vars), dtype=bool)
    for i, name in enumerate(variable_names):
        for j in range(n_vars):
            if x_symbols[j] in equations[name].free_symbols:
                adj[i, j] = True

    # Influence graph: j influences k if j appears in equation for k
    inf = np.zeros((n_vars, n_vars), dtype=bool)
    for k in range(n_vars):
        for l in range(n_vars):
            if adj[k, l]:
                inf[l, k] = True

    def bfs(src, tgt):
        if src == tgt:
            return None
        visited, queue = {src}, deque([(src, [src])])
        while queue:
            cur, path = queue.popleft()
            for nxt in range(n_vars):
                if inf[cur, nxt] and nxt not in visited:
                    new_path = path + [nxt]
                    if nxt == tgt:
                        return new_path
                    visited.add(nxt)
                    queue.append((nxt, new_path))
        return None

    cl = {}
    for i in range(n_vars):
        for j in range(n_vars):
            ks = kan_signs[(i, j)]['sign']
            # 'absent' is the Phase-2 / thesis label; 'zero' kept for old pickles
            if ks in ('absent', 'zero'):
                cat, path = 'absent', None
            elif adj[i, j]:
                cat, path = 'direct', [j, i]
            else:
                path = bfs(j, i)
                cat = 'indirect' if path else 'unresolved'
            cl[(i, j)] = {
                'category': cat,
                'kan_sign': ks,
                'path':     path,
                'path_str': ' → '.join(variable_names[p] for p in path) if path else None,
            }
    return cl


# ── Dynamic SD graph (KAN-derived) ───────────────────────────

def build_dynamic_sd_graph(kan_sign_traj, variable_names,
                           absent_frac=None, definite=None,
                           window=None, threshold=None):
    """
    Build an SD graph from KAN Jacobian sign trajectories with dynamic polarities.

    Uses classify_sign (same rule as global / per-phase summaries):
      no edge if absent; '+' / '-' if definite; '+/-' if mixed.

    Args:
        kan_sign_traj:   (n_timesteps, n_vars, n_vars) array of +1/0/-1
        variable_names:  list of variable name strings (ordered as in the Jacobian)
        window:          optional (start, end) tuple for phase-specific graphs
        threshold:       deprecated alias for absent_frac (older call sites)
    """
    from phase_transitions import classify_sign

    if threshold is not None:
        absent_frac = threshold
    if absent_frac is None:
        absent_frac = config.ABSENT_FRACTION
    if definite is None:
        definite = config.GLOBAL_SIGN_DEFINITE

    G = nx.DiGraph()
    n_vars = len(variable_names)

    for name in variable_names:
        G.add_node(name, type='stock')

    signs = kan_sign_traj[window[0]:window[1]] if window is not None else kan_sign_traj

    for i in range(n_vars):
        for j in range(n_vars):
            if i == j:
                continue  # skip self-loops for graph clarity

            s = signs[:, i, j]
            pos_frac = float(np.mean(s > 0))
            neg_frac = float(np.mean(s < 0))
            zero_frac = float(np.mean(s == 0))
            label = classify_sign(pos_frac, neg_frac, zero_frac,
                                  definite=definite, absent_frac=absent_frac)
            if label == 'absent':
                continue
            if label == 'positive':
                polarity = '+'
            elif label == 'negative':
                polarity = '-'
            else:
                polarity = '+/-'

            G.add_edge(variable_names[j], variable_names[i],
                       polarity=polarity,
                       pos_frac=round(pos_frac, 2),
                       neg_frac=round(neg_frac, 2),
                       zero_frac=round(zero_frac, 2))

    return G


# ── Text-mode reporting ──────────────────────────────────────

def print_sd_graph(G, title="SD Graph"):
    """Print SD graph edges with polarities."""
    print(f"\n{title}")
    print("-" * 50)
    edges = sorted(G.edges(data=True), key=lambda x: (x[1], x[0]))
    for u, v, d in edges:
        pol = d.get('polarity', '?')
        extra = ""
        if pol == '+/-':
            extra = f"  (pos={d.get('pos_frac', '?')}, neg={d.get('neg_frac', '?')})"
        print(f"  {u:>8s} ──{pol:^5s}──> {v:<8s}{extra}")
    print(f"  Edges: {G.number_of_edges()}")


def compare_sd_graphs(graphs, labels):
    """Compare multiple SD graphs (e.g., per phase). Show edges that
    appear/disappear or change polarity across phases."""
    all_edges = set()
    for G in graphs:
        for u, v in G.edges():
            all_edges.add((u, v))

    print(f"\n{'Edge':<25s}", end='')
    for label in labels:
        print(f"{label:<12s}", end='')
    print("Change?")
    print("-" * (25 + 12 * len(labels) + 8))

    for u, v in sorted(all_edges):
        pols = []
        for G in graphs:
            if G.has_edge(u, v):
                pols.append(G[u][v].get('polarity', '?'))
            else:
                pols.append('—')

        changed = len(set(pols)) > 1
        label = f"{u}→{v}"
        print(f"  {label:<23s}", end='')
        for p in pols:
            print(f"{p:<12s}", end='')
        print("  ←CHANGE" if changed else "")


# ── Visualization ────────────────────────────────────────────

def plot_sd_graph(G, title="SD Graph", figsize=(12, 8), save_path=None):
    """Visualize a dynamic SD graph with edges colored by polarity."""
    fig, ax = plt.subplots(1, 1, figsize=figsize)

    pos = nx.spring_layout(G, k=2, seed=42)

    # Stock nodes
    stock_nodes = [n for n, d in G.nodes(data=True) if d.get('type') == 'stock']
    nx.draw_networkx_nodes(G, pos, nodelist=stock_nodes, node_color='#4A90D9',
                           node_size=2000, alpha=0.9, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=11, font_weight='bold', ax=ax)

    # Draw edges by polarity group
    for pol_type, color, style, width in [
        ('+',   '#2ecc71', 'solid',  2.0),
        ('-',   '#e74c3c', 'solid',  2.0),
        ('+/-', '#f39c12', 'dashed', 1.5),
    ]:
        edges = [(u, v) for u, v, d in G.edges(data=True) if d.get('polarity') == pol_type]
        if edges:
            nx.draw_networkx_edges(G, pos, edgelist=edges, edge_color=color,
                                   style=style, width=width, arrows=True,
                                   arrowsize=20, connectionstyle='arc3,rad=0.1',
                                   ax=ax, alpha=0.8)

    # Polarity labels on edges
    edge_labels = {(u, v): d.get('polarity', '') for u, v, d in G.edges(data=True)}
    nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_labels, font_size=9, ax=ax)

    legend_patches = [
        mpatches.Patch(color='#2ecc71', label='Positive (+)'),
        mpatches.Patch(color='#e74c3c', label='Negative (−)'),
        mpatches.Patch(color='#f39c12', label='Time-varying (+/−)'),
    ]
    ax.legend(handles=legend_patches, loc='upper left', fontsize=10)

    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.axis('off')
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, bbox_inches='tight', dpi=150)
        print(f"Saved: {save_path}")
    plt.show()


