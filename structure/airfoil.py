# airfoil.py
# Step 0: shape numbers of the airfoil, for chord = 1
#   a    = area of the airfoil       (trapezoids around the outline)
#   p    = length of the outline     (add up all the small straight pieces)
#   t_25 = thickness at x = 0.25     (this is where the spar is)
#   x_c  = x of the area centroid    (trapezoid areas times their middle x, divided by a)
#
# The airfoil comes from a .dat file (Selig format: name line, then x y from the
# trailing edge over the upper side to the leading edge and back along the lower side),
# or from the NACA 4-digit equations. Both give the same kind of outline, and the
# shape numbers are always calculated from the outline in the same way
# (the method from the folder "airfoil calculation method").

import math


class Airfoil:
    # Airfoil("path/to/file.dat") or Airfoil("NACA2412")

    def __init__(self, name, n_points=201):
        self.name = name

        # 1) the outline: x, y going around the airfoil (TE -> upper -> LE -> lower -> TE)
        if name.lower().endswith(".dat"):
            self.x, self.y = read_dat_file(name)
        else:
            digits = name.upper().replace("NACA", "").strip()  # "NACA2412" -> "2412"
            if len(digits) != 4:
                raise ValueError("use a .dat file or a NACA 4-digit name, got " + name)
            self.x, self.y = make_naca_outline(digits, n_points)

        # 2) the shape numbers from the outline
        self.a = area(self.x, self.y)
        self.p = perimeter(self.x, self.y)
        self.x_c = centroid_x(self.x, self.y)
        self.t_25 = thickness_at(self.x, self.y, 0.25)


def read_dat_file(path):
    # dat file: first line is the name, then one "x y" pair per line
    file = open(path)
    lines = file.readlines()
    file.close()

    x = []
    y = []
    for line in lines[1:]:  # skip the name line
        parts = line.split()
        if len(parts) == 2:
            x.append(float(parts[0]))
            y.append(float(parts[1]))
    return x, y


def next_index(i, n):
    # the point after point i; after the last point we go back to the first one
    if i == n - 1:
        return 0
    return i + 1


def area(x, y):
    # for every straight piece: trapezoid between the piece and the x-axis,
    #   (x2 - x1) * (y1 + y2) / 2
    # going around, one side counts positive and the other negative,
    # so the sum is the area inside the outline
    total = 0.0
    n = len(x)
    for i in range(n):
        j = next_index(i, n)
        total = total + (x[j] - x[i]) * (y[i] + y[j]) / 2
    return abs(total)


def perimeter(x, y):
    # sum of the lengths of all straight pieces (the outline is closed at the trailing edge)
    total = 0.0
    n = len(x)
    for i in range(n):
        j = next_index(i, n)
        total = total + math.sqrt((x[j] - x[i])**2 + (y[j] - y[i])**2)
    return total


def centroid_x(x, y):
    # x of the area centroid: every trapezoid area times the x in the middle of its piece,
    # added up and divided by the total area (same signs as in area())
    total_area = 0.0
    total_moment = 0.0
    n = len(x)
    for i in range(n):
        j = next_index(i, n)
        piece_area = (x[j] - x[i]) * (y[i] + y[j]) / 2
        x_middle = (x[i] + x[j]) / 2
        total_area = total_area + piece_area
        total_moment = total_moment + piece_area * x_middle
    return total_moment / total_area


def thickness_at(x, y, x_position):
    # the leading edge is the point with the smallest x;
    # before it is the upper side, after it the lower side
    i_le = 0
    for i in range(len(x)):
        if x[i] < x[i_le]:
            i_le = i

    y_upper = y_on_side(x[0:i_le + 1], y[0:i_le + 1], x_position)
    y_lower = y_on_side(x[i_le:], y[i_le:], x_position)
    return abs(y_upper - y_lower)


def y_on_side(x, y, x_position):
    # find the straight piece that crosses x_position and interpolate y on it
    for i in range(len(x) - 1):
        x1 = x[i]
        x2 = x[i + 1]
        if min(x1, x2) <= x_position <= max(x1, x2) and x1 != x2:
            return y[i] + (y[i + 1] - y[i]) * (x_position - x1) / (x2 - x1)
    raise ValueError("x = " + str(x_position) + " is not on this side of the airfoil")


def make_naca_outline(digits, n_points):
    # NACA 4-digit equations (Abbott & von Doenhoff, chapter 6), cosine spacing
    m = int(digits[0]) / 100  # biggest camber
    p = int(digits[1]) / 10  # where the biggest camber is
    t = int(digits[2:4]) / 100  # biggest thickness

    x_upper = []
    y_upper = []
    x_lower = []
    y_lower = []
    for i in range(n_points):
        x = 0.5 * (1 - math.cos(math.pi * i / (n_points - 1)))  # from LE (0) to TE (1)

        # half of the thickness
        y_t = t / 0.2 * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x**2
                         + 0.2843 * x**3 - 0.1015 * x**4)

        # camber line y_c and its slope
        if m == 0:
            y_c = 0.0
            slope = 0.0
        elif x < p:
            y_c = m / p**2 * (2 * p * x - x**2)
            slope = 2 * m / p**2 * (p - x)
        else:
            y_c = m / (1 - p)**2 * (1 - 2 * p + 2 * p * x - x**2)
            slope = 2 * m / (1 - p)**2 * (p - x)
        theta = math.atan(slope)

        # the thickness is put on at a right angle to the camber line
        x_upper.append(x - y_t * math.sin(theta))
        y_upper.append(y_c + y_t * math.cos(theta))
        x_lower.append(x + y_t * math.sin(theta))
        y_lower.append(y_c - y_t * math.cos(theta))

    # outline like a dat file: upper side from TE to LE, then lower side from LE to TE
    x_outline = []
    y_outline = []
    for i in range(n_points - 1, -1, -1):
        x_outline.append(x_upper[i])
        y_outline.append(y_upper[i])
    for i in range(1, n_points):  # skip the LE, it is already in the list
        x_outline.append(x_lower[i])
        y_outline.append(y_lower[i])
    return x_outline, y_outline
