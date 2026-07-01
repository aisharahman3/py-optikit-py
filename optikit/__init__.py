import math

def snell(n1, n2, theta_deg):
    s = n1 * math.sin(math.radians(theta_deg)) / n2
    if abs(s) > 1.0:
        raise ValueError("total internal reflection")
    return math.degrees(math.asin(s))

def critical_angle(n1, n2):
    if n1 <= n2:
        raise ValueError("need n1 > n2")
    return math.degrees(math.asin(n2 / n1))

def thin_lens(f, do):
    return 1.0 / (1.0 / f - 1.0 / do)

def magnification(di, do):
    return -di / do

# --- ray transfer (ABCD) matrices; ray vector is (height, angle) ---
def free_space(d):
    return [[1.0, d], [0.0, 1.0]]

def thin_lens_matrix(f):
    return [[1.0, 0.0], [-1.0 / f, 1.0]]

def _matmul(a, b):
    return [[a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]],
            [a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]]]

def system(*elements):
    m = [[1.0, 0.0], [0.0, 1.0]]
    for e in elements:          # left-to-right optical order
        m = _matmul(e, m)
    return m

def propagate(matrix, height, angle):
    h = matrix[0][0] * height + matrix[0][1] * angle
    a = matrix[1][0] * height + matrix[1][1] * angle
    return h, a
