import networkx as nx

def _loop_polarity(sd_graph, cycle):
    """Product of edge polarities around a cycle (+1 reinforcing, -1 balancing)."""
    pol = 1
    for k in range(len(cycle)):
        u, v = cycle[k], cycle[(k + 1) % len(cycle)]
        if not sd_graph.has_edge(u, v):
            return 0
        if sd_graph[u][v].get('polarity', '+') == '-':
            pol *= -1
    return pol


def check_behavioral_consistency(sd_graph, data_properties, variable_names):
    """
    Check whether the SD graph structure is consistent with observed behavior.
    Oscillating variables must sit on a negative (balancing) feedback loop.
    """
    findings = []
    oscillating = [n for n, p in data_properties.items() if p.get('oscillates')]
    has_neg_loop = {n: False for n in oscillating}

    # Enumerate cycles only when a variable oscillates. On dense graphs
    # listing every simple cycle is exponential.
    if oscillating:
        still_need = set(oscillating)
        for cycle in nx.simple_cycles(sd_graph):
            if len(cycle) < 2 or not still_need.intersection(cycle):
                continue
            if _loop_polarity(sd_graph, cycle) < 0:
                for n in list(still_need):
                    if n in cycle:
                        has_neg_loop[n] = True
                        still_need.discard(n)
                if not still_need:
                    break

    for name, props in data_properties.items():
        if props.get('oscillates', False):
            findings.append({
                'variable': name,
                'behavior': 'oscillates',
                'has_required_loop': has_neg_loop[name],
                'consistent': has_neg_loop[name],
            })
        if props.get('monotonic_decrease', False):
            findings.append({
                'variable': name,
                'behavior': 'monotonic_decrease',
                'consistent': True,  # Any structure can produce decay
            })

    return findings
