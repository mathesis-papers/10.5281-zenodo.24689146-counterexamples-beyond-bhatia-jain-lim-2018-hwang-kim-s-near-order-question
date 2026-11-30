from fractions import Fraction
import json


class Exact:
    def __init__(self, value=0, terms=None):
        self.terms = terms if terms is not None else {(0, 0, 0): Fraction(value)}
        self.terms = {basis: coefficient for basis, coefficient in self.terms.items() if coefficient}

    def __add__(self, other):
        other = other if isinstance(other, Exact) else Exact(other)
        terms = dict(self.terms)
        for basis, coefficient in other.terms.items():
            terms[basis] = terms.get(basis, Fraction(0)) + coefficient
        return Exact(terms=terms)

    __radd__ = __add__

    def __neg__(self):
        return Exact(terms={basis: -coefficient for basis, coefficient in self.terms.items()})

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = other if isinstance(other, Exact) else Exact(other)
        terms = {}
        for left, left_coefficient in self.terms.items():
            for right, right_coefficient in other.terms.items():
                powers = tuple(first + second for first, second in zip(left, right))
                basis = (powers[0] % 4, powers[1] % 2, powers[2] % 2)
                coefficient = left_coefficient * right_coefficient
                coefficient *= 2 ** (powers[0] // 4)
                coefficient *= 15 ** (powers[1] // 2)
                coefficient *= 265 ** (powers[2] // 2)
                terms[basis] = terms.get(basis, Fraction(0)) + coefficient
        return Exact(terms=terms)

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * Fraction(1, scalar)

    def __pow__(self, power):
        result = Exact(1)
        for step in range(power):
            result = result * self
        return result

    def __eq__(self, other):
        other = other if isinstance(other, Exact) else Exact(other)
        return self.terms == other.terms


def matrix(entries):
    return [[entry if isinstance(entry, Exact) else Exact(entry) for entry in row] for row in entries]


def multiply(left, right):
    return [[sum(left[row][inner] * right[inner][column] for inner in range(2))
             for column in range(2)] for row in range(2)]


def add(left, right):
    return [[left[row][column] + right[row][column] for column in range(2)] for row in range(2)]


def scale(scalar, value):
    return [[scalar * entry for entry in row] for row in value]


def transpose(value):
    return [list(column) for column in zip(*value)]


def determinant(value):
    return value[0][0] * value[1][1] - value[0][1] * value[1][0]


def trace(value):
    return value[0][0] + value[1][1]


def require(condition, name):
    if not condition:
        raise ValueError(name)
    checks.append(name)


def interval_text(lower, upper):
    return {'lower': str(lower), 'upper': str(upper)}


def verify():
    global checks
    checks = []
    fraction = Fraction
    fourth_root = Exact(terms={(1, 0, 0): fraction(1)})
    root_fifteen = Exact(terms={(0, 1, 0): fraction(1)})
    root_265 = Exact(terms={(0, 0, 1): fraction(1)})
    inverse_fourth_root = fourth_root ** 3 / 2
    inverse_root_265 = root_265 / 265
    identity = matrix([[1, 0], [0, 1]])
    first = matrix([[4, 0], [0, 1]])
    second = scale(fraction(1, 64), matrix([[19, -3 * root_fifteen], [-3 * root_fifteen, 61]]))
    transport = scale(inverse_root_265 / 8, matrix([[35, -3 * root_fifteen], [-3 * root_fifteen, 125]]))
    rotation = scale(fraction(1, 4), matrix([[root_fifteen, -1], [1, root_fifteen]]))
    signature = scale(fraction(1, 4), matrix([[1, -root_fifteen], [-root_fifteen, -1]]))
    logarithmic_mean = scale(fraction(1, 8), matrix([
        [5 * fourth_root + 3 * inverse_fourth_root, -root_fifteen * (fourth_root - inverse_fourth_root)],
        [-root_fifteen * (fourth_root - inverse_fourth_root), 3 * fourth_root + 5 * inverse_fourth_root]]))
    midpoint = scale(fraction(1, 2), add(identity, transport))
    wasserstein = multiply(multiply(midpoint, first), midpoint)
    determinant_root = Exact(fraction(5, 8)) + 10 * inverse_root_265
    require(fourth_root * inverse_fourth_root == 1, 'u reciprocal')
    require(root_265 * inverse_root_265 == 1, 'z reciprocal')
    require(multiply(transpose(rotation), rotation) == identity, 'rotation orthogonality')
    require(multiply(multiply(rotation, matrix([[fraction(1, 4), 0], [0, 1]])), transpose(rotation)) == second,
            'B eigenvalues 1/4 and 1')
    require(multiply(signature, signature) == identity, 'logarithm signature squares to I')
    require(determinant(rotation) == 1, 'rotation determinant equals one')
    require(matrix([[1, 0], [0, 0]]) == add(scale(fraction(1, 4), signature),
            multiply(multiply(rotation, matrix([[1, 0], [0, 0]])), transpose(rotation))),
            'half-logarithm coefficient equals signature/4')
    require(multiply(multiply(transport, first), transport) == second, 'K A K = B')
    require(determinant(first) == 4, 'det A = 4')
    require(determinant(second) == fraction(1, 4), 'det B = 1/4')
    require(determinant(transport) == fraction(1, 4), 'det K = 1/4')
    require(trace(transport) == 20 * inverse_root_265, 'tr K = 20/z')
    require(logarithmic_mean == add(scale((fourth_root + inverse_fourth_root) / 2, identity),
            scale((fourth_root - inverse_fourth_root) / 2, signature)), 'L exponential formula')
    require(determinant(logarithmic_mean) == 1, 'det L = 1')
    require(determinant(wasserstein) == determinant_root ** 2, 'det W = d squared')
    require(trace(wasserstein) == Exact(fraction(25, 16)) + fraction(265, 16) * inverse_root_265,
            'tr W formula')
    require(trace(logarithmic_mean) == fourth_root + inverse_fourth_root, 'tr L formula')
    mixed_trace = (fraction(115, 128) * fourth_root + fraction(325, 32) * fourth_root * inverse_root_265
                   + fraction(85, 128) * inverse_fourth_root + fraction(205, 32) * inverse_fourth_root * inverse_root_265)
    require(trace(multiply(logarithmic_mean, wasserstein)) == mixed_trace, 'tr L W formula')
    denominator = 10 ** 15
    lower_u = fraction(1189207115002721, denominator)
    upper_u = fraction(1189207115002722, denominator)
    lower_z = fraction(16278820596099706, denominator)
    upper_z = fraction(16278820596099707, denominator)
    require(0 < lower_u and lower_u ** 4 < 2 < upper_u ** 4, 'positive fourth-root interval')
    require(0 < lower_z and lower_z ** 2 < 265 < upper_z ** 2, 'positive square-root interval')
    lower_d = fraction(5, 8) + 10 / upper_z
    upper_d = fraction(5, 8) + 10 / lower_z
    lower_trace_w = fraction(25, 16) + fraction(265, 16) / upper_z
    upper_trace_w = fraction(25, 16) + fraction(265, 16) / lower_z
    lower_trace_l = lower_u + 1 / upper_u
    upper_trace_l = upper_u + 1 / lower_u
    lower_mixed = (fraction(115, 128) * lower_u + fraction(325, 32) * lower_u / upper_z
                   + fraction(85, 128) / upper_u + fraction(205, 32) / (upper_u * upper_z))
    upper_mixed = (fraction(115, 128) * upper_u + fraction(325, 32) * upper_u / lower_z
                   + fraction(85, 128) / lower_u + fraction(205, 32) / (lower_u * lower_z))
    lower_obstruction = (lower_trace_w + lower_d * lower_trace_l) ** 2 - (1 + upper_d) ** 2 * (upper_mixed + 2 * upper_d)
    upper_obstruction = (upper_trace_w + upper_d * upper_trace_l) ** 2 - (1 + lower_d) ** 2 * (lower_mixed + 2 * lower_d)
    public_lower = fraction(1205118538, 10 ** 12)
    public_upper = fraction(1205118539, 10 ** 12)
    require(fraction(3, 2500) < public_lower < lower_obstruction < upper_obstruction < public_upper,
            'strict trace obstruction greater than 3/2500')
    require(lower_d > 1, 'determinant of C greater than 1')
    require(lower_trace_w > 2 * upper_u, 'largest eigenvalue of W greater than u')
    lower_characteristic = 1 / upper_u ** 2 - upper_trace_w / lower_u + lower_d ** 2
    require(lower_trace_w > 2 / lower_u and lower_characteristic > 0,
            'smallest eigenvalue of W greater than 1/u')
    require(fraction(9 * 90 - 4 * 3, 16 * 399) == fraction(1, 8),
            'second transport determinant equals 1/8')
    require(fraction(9 * 9 * 256 + 4 * 3, 16 * 399) == fraction(13, 4)
            and fraction(2 * (9 * 256 + 90), 16 * 399) == fraction(3, 4)
            and fraction(4 * 3 * 256 + 90 * 90, 16 * 399) == fraction(7, 4),
            'second transport K_star A_star K_star = B_star')
    require(fraction(3, 4) ** 2 + fraction(3, 16) == fraction(3, 4)
            and fraction(1, 16) + fraction(3, 16) == fraction(1, 4)
            and fraction(3, 4) + fraction(1, 4) == 1,
            'second logarithm projection Q squared equals Q')
    require(fraction(51, 8) + fraction(1, 8) == fraction(13, 2)
            and fraction(51, 8) * fraction(1, 8) - fraction(3, 64) == fraction(3, 4)
            and fraction(13, 2) ** 2 - 4 * fraction(3, 4) == fraction(157, 4),
            'second logarithm eigenvalue discriminant equals 157/4')
    require(fraction(9, 16) * 257 + fraction(1, 16) * 5 == fraction(1159, 8)
            and fraction(3, 8) * fraction(9 * 256 + 90, 4) == fraction(3591, 16),
            'second Wasserstein trace coefficients')
    require(16 * (fraction(9, 16) + fraction(1, 128)) == fraction(73, 8)
            and 16 * fraction(3, 16) * fraction(99, 4) == fraction(297, 4),
            'second Wasserstein determinant-root coefficients')
    second_lower = fraction(1997, 100)
    second_upper = fraction(999, 50)
    threshold = fraction(107, 100)
    require(0 < second_lower and second_lower ** 2 < 399 < second_upper ** 2,
            'second positive square-root interval')
    second_trace_lower = fraction(1159, 8) + fraction(3591, 16) / second_upper
    second_det_upper = fraction(73, 8) + fraction(297, 4) / second_lower
    second_characteristic_upper = threshold ** 2 - threshold * second_trace_lower + second_det_upper ** 2
    require(second_characteristic_upper < -fraction(9, 10),
            'second Wasserstein characteristic polynomial negative at 107/100')
    require(157 < fraction(63, 5) ** 2 and fraction(13, 4) - fraction(63, 20) == fraction(1, 10),
            'second logarithmic minimum exponent greater than 1/10')
    require(threshold ** 10 < 2,
            '107/100 smaller than positive tenth root of 2')
    return {
        'arithmetic': 'Exact rational arithmetic and polynomial reduction by u^4=2, g^2=15, z^2=265',
        'checks': checks,
        'check_count': len(checks),
        'trace_obstruction_interval': interval_text(public_lower, public_upper),
        'entrywise_counterexample': {
            'threshold': str(threshold),
            'wasserstein_characteristic_upper': str(second_characteristic_upper),
            'comparison': 'lambda_min(W_star) < 107/100 < 2^(1/10) < lambda_min(L_star)'
        },
        'coverage': {
            'finite_checks': 'Both witnesses: matrix identities, radical bounds, trace obstruction, eigenvalue and characteristic-polynomial inequalities',
            'written_proofs': 'Barycenter identification, exact trace criterion, both spectral comparisons, commuting equality and dimension/input extensions',
            'lean_declaration': 'D5.S3.Quantum.Matrix.HwangKimNearOrderRefutation.result states the negation of the universal near-order inequality'
        },
        'status': 'pass'
    }


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
