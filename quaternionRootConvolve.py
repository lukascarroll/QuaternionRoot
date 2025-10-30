import math
import json


# Quaternion Math Library (Using Dictionaries)


def q_add(q1, q2):
    """Adds two quaternions."""
    return {'w': q1['w'] + q2['w'], 'x': q1['x'] + q2['x'], 'y': q1['y'] + q2['y'], 'z': q1['z'] + q2['z']}

def q_multiply(q1, q2):
    """Multiplies two quaternions (order matters)."""
    return {
        'w': q1['w'] * q2['w'] - q1['x'] * q2['x'] - q1['y'] * q2['y'] - q1['z'] * q2['z'],
        'x': q1['w'] * q2['x'] + q1['x'] * q2['w'] + q1['y'] * q2['z'] - q1['z'] * q2['y'],
        'y': q1['w'] * q2['y'] - q1['x'] * q2['z'] + q1['y'] * q2['w'] + q1['z'] * q2['x'],
        'z': q1['w'] * q2['z'] + q1['x'] * q2['y'] - q1['y'] * q2['x'] + q1['z'] * q2['w']
    }

def q_inverse(q):
    """Calculates the inverse of a quaternion."""
    n2 = q['w']**2 + q['x']**2 + q['y']**2 + q['z']**2
    if n2 == 0:
        return {'w': 0, 'x': 0, 'y': 0, 'z': 0}
    conj = {'w': q['w'], 'x': -q['x'], 'y': -q['y'], 'z': -q['z']}
    return {'w': conj['w'] / n2, 'x': conj['x'] / n2, 'y': conj['y'] / n2, 'z': conj['z'] / n2}

def q_power(q, exp):
    """Calculates integer powers of a quaternion."""
    if exp == 0:
        return {'w': 1, 'x': 0, 'y': 0, 'z': 0}
    if exp == 1:
        return q
    result = q
    for _ in range(1, exp):
        result = q_multiply(result, q)
    return result

def q_norm(q):
    """Calculates the magnitude of a quaternion."""
    return math.sqrt(q['w']**2 + q['x']**2 + q['y']**2 + q['z']**2)

def q_scale(q, s):
    """Multiplies a quaternion by a scalar."""
    return {'w': q['w'] * s, 'x': q['x'] * s, 'y': q['y'] * s, 'z': q['z'] * s}


# "Fixed Denominator" Approximator for Quaternions

def convolveQ(p1, p2):
    """Convolves two polynomials with quaternion coefficients."""
    new_deg = (len(p1) - 1) + (len(p2) - 1)
    result = [{'w': 0, 'x': 0, 'y': 0, 'z': 0} for _ in range(new_deg + 1)]
    for i, c1 in enumerate(p1):
        for j, c2 in enumerate(p2):
            result[i + j] = q_add(result[i + j], q_multiply(c1, c2))
    return result

def polyvalQ(p, x, degree, mul_order='left'):
    """Evaluates a quaternion polynomial with a specific degree and multiplication rule."""
    result = {'w': 0, 'x': 0, 'y': 0, 'z': 0}
    for i, coeff in enumerate(p):
        power = degree - i
        if power < 0:
            break
        x_pow = q_power(x, power)
        term = q_multiply(coeff, x_pow) if mul_order == 'left' else q_multiply(x_pow, coeff)
        result = q_add(result, term)
    return result

class QuaternionApproximator:
    def __init__(self, gen_str, n, k, g):
        gen_coeffs = json.loads(gen_str.replace("'", '"'))
        generator_poly = []
        for c in gen_coeffs:
            if isinstance(c, str):
                parts = [float(p) for p in c.strip()[1:-1].split(',')]
                generator_poly.append({'w': parts[0], 'x': parts[1], 'y': parts[2], 'z': parts[3]})
            else:
                generator_poly.append({'w': float(c), 'x': 0, 'y': 0, 'z': 0})

        master_poly = generator_poly
        for _ in range(n - 1):
            master_poly = convolveQ(master_poly, generator_poly)
            
            max_norm = max(q_norm(c) for c in master_poly)
            if max_norm > 1e100:
                master_poly = [q_scale(c, 1.0 / max_norm) for c in master_poly]
        
        self.coeffs_B = [master_poly[i] for i in range(0, len(master_poly), g)]
        self.coeffs_A = [master_poly[i] for i in range(k, len(master_poly), g)]
        self.degree = len(self.coeffs_A) - 1

    def evaluate(self, x, mul_order='left', div_order='left'):
        """Evaluates the rational function with selectable multiplication and division rules."""
        val_A = polyvalQ(self.coeffs_A, x, self.degree, mul_order)
        val_B = polyvalQ(self.coeffs_B, x, self.degree, mul_order)
        
        inv_B = q_inverse(val_B)
        if q_norm(inv_B) == 0:
            return None
            
        return q_multiply(val_A, inv_B) if div_order == 'left' else q_multiply(inv_B, val_A)


# Main Execution Block

if __name__ == '__main__':
    # --- USER CONTROLS ---
    
    X_to_test = {'w': 5, 'x': 4, 'y': 3, 'z': 2} # {'w': 1.871555, 'x': 0.390965, 'y': 0.293224, 'z': 0.195482}#
    
    k_val = 1
    g_val = 6
    n_to_test = 130
    generator_string = '["(0,1,1,1)", "(0,1,1,1)"]' # P(x) = (1+k)x + (1+k)
    
    # --- Experiment 1: Left Multiplication, Left Division ---
    print("--- Experiment 1: Left Mult, Left Div ---")
    print(f"you are finding ({X_to_test})^{k_val}/{g_val} with {generator_string}")
    approximator1 = QuaternionApproximator(generator_string, n_to_test, k_val, g_val)
    result1 = approximator1.evaluate(X_to_test, mul_order='left', div_order='left')
    
    if result1:
        print(f"Result: w={result1['w']:.6f}, i={result1['x']:.6f}, j={result1['y']:.6f}, z={result1['z']:.6f}")
        res1_sq = q_power(result1, g_val)
        print(f"result^{g_val}: w={res1_sq['w']:.6f}, i={res1_sq['x']:.6f}, j={res1_sq['y']:.6f}, z={res1_sq['z']:.6f}")

    print("\n" + "="*50 + "\n")

    # --- Experiment 2: Right Multiplication, Left Division ---
    print("--- Experiment 2: Right Mult, Left Div ---")
    approximator2 = QuaternionApproximator(generator_string, n_to_test, k_val, g_val)
    result2 = approximator2.evaluate(X_to_test, mul_order='right', div_order='left')

    if result2:
        print(f"Result: w={result2['w']:.6f}, i={result2['x']:.6f}, j={result2['y']:.6f}, z={result2['z']:.6f}")
        res2_cb = q_power(result2, g_val)
        print(f"result^{g_val}: w={res2_cb['w']:.6f}, i={res2_cb['x']:.6f}, j={res2_cb['y']:.6f}, z={res2_cb['z']:.6f}")


