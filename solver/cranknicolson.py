from node import Node

from typing import Tuple

import math

import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

# Constant
kappa = float(0.835)

# Counts how many steps fit in the length of the rod or the total time. Raises an error if the setting can't be used.
def count_steps(total: float, step: float, total_name: str, step_name: str, minimum: int) -> int:

    if total <= 0 or step <= 0:
        raise ValueError("{a} and {b} must both be more than 0.".format(a=total_name, b=step_name))

    steps = round(total / step)

    if abs(steps * step - total) > 1e-9 * total:
        raise ValueError("{b} = {step:g} does not divide {a} = {total:g} evenly.".format(a=total_name, b=step_name, step=step, total=total))

    if steps < minimum:
        raise ValueError("{b} = {step:g} is too large. It must fit into {a} = {total:g} at least {minimum} times.".format(a=total_name, b=step_name, step=step, total=total, minimum=minimum))

    return steps

# An equation used for groups of nodes with the left being a boundary condition (equation 9 in the report).
def solving_equation1(known: list[Node], deltax: float, deltat: float) -> Tuple[float, list[float]]:

    # Calculates known term.
    T_iminus1_j = known[0].value
    T_i_j = known[1].value
    T_iplus1_j = known[2].value
    T_iminus1_jplus1 = known[3].value

    gamma = ( ( 2 * deltax * deltax ) / ( kappa * deltat ) )

    known_term = ( ( T_iminus1_j / ( gamma + 2 ) ) + ( ( T_i_j * ( gamma - 2 ) ) / ( gamma + 2 ) ) + ( T_iplus1_j / (gamma + 2) ) + ( T_iminus1_jplus1 / ( gamma + 2 ) ) )

    # Calculates coefficient of unknown terms.
    coef_of_T_iplus1_jplus1 = ( -1 * ( 1 / ( gamma + 2 ) ) )
    unknown_coef = [1, coef_of_T_iplus1_jplus1]

    return known_term, unknown_coef

# An equation used for groups of nodes with no boundary conditions present (equation 11 in the report).
def solving_equation2(known: list[Node], deltax: float, deltat: float) -> Tuple[float, list[float]]:

    # Calculates known term.
    T_iminus1_j = known[0].value
    T_i_j = known[1].value
    T_iplus1_j = known[2].value

    gamma = ( ( 2 * deltax * deltax ) / ( kappa * deltat ) )

    known_term = ( ( T_iminus1_j / ( gamma + 2 ) ) + ( ( T_i_j * ( gamma - 2 ) ) / ( gamma + 2 ) ) + ( T_iplus1_j / (gamma + 2) ) )

    # Calculates coefficient of unknown terms.
    coef_of_T_iminus1_jplus1 = ( -1 * ( 1 / ( gamma + 2 ) ) )
    coef_of_T_iplus1_jplus1 = ( -1 * ( 1 / ( gamma + 2 ) ) )
    unknown_coef = [coef_of_T_iminus1_jplus1, 1, coef_of_T_iplus1_jplus1]

    return known_term, unknown_coef

# An equation used for groups of nodes with the right being a boundary condition (equation 10 in the report).
def solving_equation3(known: list[Node], deltax: float, deltat: float) -> Tuple[float, list[float]]:

    # Calculates known term.
    T_iminus1_j = known[0].value
    T_i_j = known[1].value
    T_iplus1_j = known[2].value
    T_iplus1_jplus1 = known[3].value

    gamma = ( ( 2 * deltax * deltax ) / ( kappa * deltat ) )

    known_term = ( ( T_iminus1_j / ( gamma + 2 ) ) + ( ( T_i_j * ( gamma - 2 ) ) / ( gamma + 2 ) ) + ( T_iplus1_j / (gamma + 2) ) + ( T_iplus1_jplus1 / ( gamma + 2 ) ) )

    # Calculates coefficient of unknown terms.
    coef_of_T_iminus1_jplus1 = ( -1 * ( 1 / ( gamma + 2 ) ) )
    unknown_coef = [coef_of_T_iminus1_jplus1, 1]

    return known_term, unknown_coef

def solve_tridiagonal_matrix(known_terms: list[float], unknown_coefs: list[list[float]]):

    # A sparse matrix set at 0 initially is used to solve for.
    tri_matrix = lil_matrix((len(unknown_coefs), len(unknown_coefs)), dtype=float)

    # Tridiagonal matrix is populated by coefficients of the unknown nodes.
    z = 0
    for i in range(len(unknown_coefs)):
        for j in range(len(unknown_coefs[i])):
            if i == 0:
                tri_matrix[i, j] = unknown_coefs[i][j]
            elif i == len(unknown_coefs) - 1:
                tri_matrix[i, len(unknown_coefs)-2 + j] = unknown_coefs[i][j]
            else:
                tri_matrix[i, j+z] = unknown_coefs[i][j]
        if i >= 1:
            z += 1

    # The right hand side of the tridiagonal matrix with known values.
    tri_matrix_rhs = np.array(known_terms, dtype=float)
    
    # Solution is generated using scipy.
    solution = spsolve(tri_matrix.tocsc(), tri_matrix_rhs)
    return solution

def solve_nodes(deltax: float, deltat: float, t: float, d: float, constant_initial: bool) -> list[Node]:

    # At least 3 parts are needed, otherwise both ends of the rod share the same neighbouring node.
    parts = count_steps(d, deltax, "d", "deltax", 3)
    timesteps = count_steps(t, deltat, "t", "deltat", 1)

    known_nodes = []

    # Same nodes stored by (i, j), which is quicker than searching the whole list.
    node_at = {}

    def add_node(i, j, value):
        node = Node(i=i, j=j, value=float(value))
        known_nodes.append(node)
        node_at[(i, j)] = node

    # Generating default nodes.
    for j in range(timesteps+1):
        add_node(0, j, 0)

    for j in range(timesteps+1):
        add_node(parts, j, 0)

    # If temperature is initially 500 uniformly along the rod.
    if constant_initial == True:
        for i in range(1, parts):
            add_node(i, 0, 500)

    # If temperature is distributed differently across rod.
    else:

        for i in range(1, parts):

            # Using equation given as T(x,0) = -xg(x - L) + c where c = 400, g = 0.1 and L = d (equation 12 in the report)
            temperature = 400 + ( ( i * deltax ) * (0.1) * ( d - ( i * deltax ) ) )
            add_node(i, 0, temperature)

    # This loop focuses on moving up vertically in the node graph.
    for y in range(timesteps):

        # Known node array is initialised, with one list for each group of nodes.
        knowns = []

        for _ in range(1, parts):
            knowns.append([])

        # Known terms and unknown coefficients are initialised for tridiagonal matrix.
        known_terms = []
        unknown_coefs = []

        # This loop focuses on moving right horizontally in the node graph.
        for x in range(parts-1):

            # This loop is responsible for checking j and j+1 nodes.
            for j in range(0+y,2+y):

                # This loop is responsible for checking i-1, i, and i+1 nodes.
                for i in range(0+x,3+x):

                    # If the node is already known, it is added to the group of nodes we are looking at.
                    if (i, j) in node_at:
                        knowns[x].append(node_at[(i, j)])

        # Three separate equations are used depending on where the group of nodes evaluated is in relation to boundary conditions.
        for z in range(len(knowns)):

            if z == 0:
                known_term, unknown_coef = solving_equation1(knowns[z], deltax, deltat)
            elif z == len(knowns) - 1:
                known_term, unknown_coef = solving_equation3(knowns[z], deltax, deltat)
            else:
                known_term, unknown_coef = solving_equation2(knowns[z], deltax, deltat)
            
            known_terms.append(known_term)
            unknown_coefs.append(unknown_coef)
        
        # Solution of tridiagonal matrix is generated to find temperature of nodes, then appended to the list of known nodes.
        solution = solve_tridiagonal_matrix(known_terms, unknown_coefs)

        i = 0
        for z in range(len(solution)):
            i += 1
            add_node(i, y+1, solution[z])

    return known_nodes

def temperature_distribution_plot(nodes, deltax, deltat):

    # Nodes are grouped by timestep, one line for each.
    timesteps = {}
    for node in nodes:
        timesteps.setdefault(node.j, []).append(node)

    last = max(timesteps)

    # More than 13 lines gets hard to read, so longer runs skip some timesteps but always keep the last one.
    gap = math.ceil(last / 12)
    shown = list(range(0, last, gap)) + [last]

    # Default colours repeat after 10 lines, so longer runs use viridis.
    if len(shown) > 10:
        colours = plt.cm.viridis(np.linspace(0, 0.9, len(shown)))
    else:
        colours = [None] * len(shown)

    # Plots graph
    for j, colour in zip(shown, colours):
        line = sorted(timesteps[j], key=lambda node: node.i)
        plt.plot([node.i * deltax for node in line], [node.value for node in line], color=colour, label="{t:g}s".format(t=j*deltat))

    title = "Temperature along the rod"
    if gap > 1:
        title += " ({shown} of {total} timesteps shown)".format(shown=len(shown), total=last+1)

    plt.title(title)
    plt.xlabel("Location in rod (cm)")
    plt.ylabel("Temperature (celsius)")

    # Long legends go beside the chart to keep the lines visible.
    if len(shown) > 10:
        plt.legend(loc="center left", bbox_to_anchor=(1, 0.5))
        plt.tight_layout()
    else:
        plt.legend()

    plt.show()

def temperature_evolution(nodes1, nodes2, nodes3, deltax, deltat, t):

    # Generates line for deltat and deltax as set
    l1  = []

    # Generates line for half of deltat
    l2 = []

    # Generates line for half of deltax (the same location is now node 2)
    l3 = []

    for node in nodes1:
        if node.i == 1:
            l1.append(node.value)

    for node in nodes2:
        if node.i == 1:
            l2.append(node.value)
    
    for node in nodes3:
        if node.i == 2:
            l3.append(node.value)

    # Generates x coordinates necessary.
    time = np.linspace(0, t, len(l1))
    time_halfstep = np.linspace(0, t, len(l2))

    # Plots graph
    plt.plot(time, l1, "b-p" ,label="Delta X = {deltax:g}cm, Delta t = {deltat:g}s".format(deltax=deltax, deltat=deltat))
    plt.plot(time_halfstep, l2, "r-" ,label="Delta X = {deltax:g}cm, Delta t = {deltat:g}s".format(deltax=deltax, deltat=deltat/2))
    plt.plot(time, l3, "k-x" ,label="Delta X = {deltax:g}cm, Delta t = {deltat:g}s".format(deltax=deltax/2, deltat=deltat))
    plt.title("Temperature over time at x = {deltax:g}cm".format(deltax=deltax))
    plt.xlabel("Time (s)")
    plt.ylabel("Temperature (celsius)")
    plt.legend()
    plt.show()

if __name__ == "__main__":

    # Settings. deltat must divide t evenly, and deltax must divide d evenly.
    deltat = 10                 # Timestep in seconds
    deltax = 20                 # Distance between nodes in cm
    t = 60                      # Total time in seconds
    d = 100                     # Length of the rod in cm
    constant_initial = False    # True starts the whole rod at 500, False uses the equation in solve_nodes

    try:
        nodes1 = solve_nodes(deltax, deltat, t, d, constant_initial)
        nodes2 = solve_nodes(deltax, deltat/2, t, d, constant_initial)
        nodes3 = solve_nodes(deltax/2, deltat, t, d, constant_initial)
    except ValueError as error:
        raise SystemExit("These settings can't be used: {error}".format(error=error))

    temperature_distribution_plot(nodes1, deltax, deltat)
    temperature_evolution(nodes1, nodes2, nodes3, deltax, deltat, t)
