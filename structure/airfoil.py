# airfoil.py
# Step 0: shape numbers of the airfoil for chord = 1 (the panels scale them with c and c^2)

import math


class Airfoil:
    """Airfoil outline (x, y going TE -> upper side -> LE -> lower side) and its shape numbers.

    Airfoil(naca="2412")           NACA 4-digit equations
    Airfoil(dat_file="foil.dat")   .dat file (Selig format)

    area, perimeter, x_centroid, thickness_25 (thickness at 25 % chord, where the spar is)
    """

    def __init__(self, naca=None, dat_file=None, n_points=201):
        if dat_file is not None:
            self.x, self.y = read_dat_file(dat_file)
        else:
            digits = str(naca).upper().replace("NACA", "").strip().zfill(4)  # 2410 -> "2410"
            self.x, self.y = naca_outline(digits, n_points)

        self.area, self.x_centroid = area_and_centroid(self.x, self.y)
        self.perimeter = perimeter(self.x, self.y)
        self.thickness_25 = thickness_at(self.x, self.y, 0.25)


def read_dat_file(path):
    # first line is the name, then one "x y" pair per line
    x, y = [], []
    with open(path) as file:
        for line in file.readlines()[1:]:
            parts = line.split()
            if len(parts) == 2:
                x.append(float(parts[0]))
                y.append(float(parts[1]))
    return x, y


def naca_outline(digits, n_points):
    # NACA 4-digit equations (Abbott & von Doenhoff), cosine spacing
    camber = int(digits[0]) / 100
    camber_position = int(digits[1]) / 10
    thickness = int(digits[2:4]) / 100

    upper, lower = [], []
    for i in range(n_points):
        x = 0.5 * (1 - math.cos(math.pi * i / (n_points - 1)))  # LE (0) -> TE (1)
        half_thickness = thickness / 0.2 * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x**2
                                            + 0.2843 * x**3 - 0.1015 * x**4)
        if camber == 0:
            y_camber, slope = 0.0, 0.0
        elif x < camber_position:
            y_camber = camber / camber_position**2 * (2 * camber_position * x - x**2)
            slope = 2 * camber / camber_position**2 * (camber_position - x)
        else:
            y_camber = camber / (1 - camber_position)**2 * (1 - 2 * camber_position
                                                          + 2 * camber_position * x - x**2)
            slope = 2 * camber / (1 - camber_position)**2 * (camber_position - x)
        angle = math.atan(slope)
        # the thickness is put on at a right angle to the camber line
        upper.append((x - half_thickness * math.sin(angle), y_camber + half_thickness * math.cos(angle)))
        lower.append((x + half_thickness * math.sin(angle), y_camber - half_thickness * math.cos(angle)))

    outline = upper[::-1] + lower[1:]  # upper TE -> LE, then lower LE -> TE (LE only once)
    return [p[0] for p in outline], [p[1] for p in outline]


def area_and_centroid(x, y):
    # trapezoid between every straight piece and the x-axis; going around the outline the
    # two sides have opposite signs, so the sum is the area inside the outline
    area, moment = 0.0, 0.0
    for i in range(len(x)):
        j = (i + 1) % len(x)  # after the last point we go back to the first one
        piece = (x[j] - x[i]) * (y[i] + y[j]) / 2
        area += piece
        moment += piece * (x[i] + x[j]) / 2
    return abs(area), moment / area


def perimeter(x, y):
    # sum of the lengths of all straight pieces (closed at the trailing edge)
    return sum(math.dist((x[i], y[i]), (x[(i + 1) % len(x)], y[(i + 1) % len(x)]))
               for i in range(len(x)))


def thickness_at(x, y, x_position):
    # the leading edge is the point with the smallest x: before it the upper side, after it the lower
    i_le = x.index(min(x))
    return abs(y_on_side(x[:i_le + 1], y[:i_le + 1], x_position)
               - y_on_side(x[i_le:], y[i_le:], x_position))


def y_on_side(x, y, x_position):
    # find the straight piece that crosses x_position and interpolate y on it
    for i in range(len(x) - 1):
        if min(x[i], x[i + 1]) <= x_position <= max(x[i], x[i + 1]) and x[i] != x[i + 1]:
            return y[i] + (y[i + 1] - y[i]) * (x_position - x[i]) / (x[i + 1] - x[i])
    raise ValueError("x = " + str(x_position) + " is not on this side of the airfoil")
