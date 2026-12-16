"""Exact local checks, not a proof of the global PDE estimates."""

from itertools import product
import json
import math
from pathlib import Path
import random
import sympy as sp


def zero(value):
    residual = sp.factor(value)
    if residual != 0:
        raise AssertionError(residual)


def target():
    height, twist, electric, magnetic, shift, offset, bias = sp.symbols('u v chi psi a c p', real=True)
    coordinates = sp.Matrix([height, twist, electric, magnetic])

    def frame(values):
        level, rotation, first, second = values
        vertical, angular, left, right = [values.jacobian(coordinates).row(index) for index in range(4)]
        return sp.Matrix.vstack(vertical, sp.exp(2*level)*(angular+first*right-second*left),
                                sp.exp(level)*left, sp.exp(level)*right)

    scaled = sp.Matrix([height-shift, sp.exp(2*shift)*twist,
                        sp.exp(shift)*electric, sp.exp(shift)*magnetic])
    translated = sp.Matrix([height, twist+offset*magnetic-bias*electric, electric-offset, magnetic-bias])
    for mapping in (scaled, translated):
        for entry in frame(mapping)-frame(coordinates):
            zero(sp.simplify(entry))
    vertical, angular, left, right = sp.eye(4).tolist()
    theta = sp.Matrix(angular)+electric*sp.Matrix(right)-magnetic*sp.Matrix(left)
    subtraction = (electric-offset)*sp.Matrix(right)-(magnetic-bias)*sp.Matrix(left)
    for entry in translated.jacobian(coordinates).row(1).T-(theta-subtraction):
        zero(entry)
    basis = sp.eye(4).columnspace()
    brackets = {(0, 1): -2*basis[1], (0, 2): -basis[2],
                (0, 3): -basis[3], (2, 3): -2*basis[1]}

    def bracket(left, right):
        return sum(((left[first]*right[second]-left[second]*right[first])*vector
                    for (first, second), vector in brackets.items()), sp.zeros(4, 1))

    def connection(left, right):
        return sp.Matrix([(bracket(left, right).dot(test)-bracket(right, test).dot(left)
                           + bracket(test, left).dot(right))/2 for test in basis])

    left = sp.Matrix(sp.symbols('x:4'))
    right = sp.Matrix(sp.symbols('y:4'))
    curvature = (connection(left, connection(right, right))
                 - connection(right, connection(left, right))
                 - connection(bracket(left, right), right))
    area = left.dot(left)*right.dot(right)-left.dot(right)**2
    kahler = left[0]*right[1]-left[1]*right[0]+left[2]*right[3]-left[3]*right[2]
    zero(curvature.dot(left)+area+3*kahler**2)
    zero(connection(left, basis[0]).dot(left)-2*left[1]**2-left[2]**2-left[3]**2)
    print('PASS target curvature and Hessian')


def identities():
    radius, rate, freq, axial = sp.symbols('rho k a z', positive=True)
    radial, tangent, mixed, second = [sp.Matrix(sp.symbols(name+':4'))
                                       for name in ('x', 'y', 'm', 's')]
    radial_second = -second-radial/radius
    norm = radial.dot(radial)+tangent.dot(tangent)
    curl = (2*radius*(radial.dot(mixed)-tangent.dot(second))-2*radial.dot(tangent)
            -2*radius*(radial_second.dot(tangent)+radial.dot(mixed)))
    zero(curl)
    lap = (radial.dot(radial)-tangent.dot(tangent)
           +2*radius*(radial.dot(radial_second)+radial.dot(second)))
    zero(lap+norm)
    twist, electric, first, other = sp.symbols('T2 E2 Ur Uz')
    zero(-((first-1/radius)**2+other**2+twist+electric)
         +2*(2*twist+electric-first/radius)+1/radius**2
         +first**2+other**2-3*twist-electric)
    zero((first**2-other**2)**2+(2*first*other)**2-(first**2+other**2)**2)
    zero((-first**2-other**2+3*twist+electric)
         +(first**2+other**2-twist-electric)-2*twist)
    zero(radius*((radial[0]+1/radius)**2-radial[0]**2)-2*(radial[0]+1/radius)+1/radius)
    zero(2*radius*tangent[0]/radius-2*tangent[0])
    profile = radius**2*sp.exp(rate*radius**2)
    cosine = sp.cos(freq*axial)
    barrier = profile*cosine**2
    zero((profile.diff(radius, 2)-profile.diff(radius)/radius)/profile
         -8*rate-4*rate**2*radius**2)
    zero(sp.trigsimp(barrier.diff(axial, 2)/profile-2*freq**2*(1-2*cosine**2)))
    zero(barrier.diff(axial)**2/(2*radius*barrier.diff(radius)*profile)
         -freq**2*sp.sin(freq*axial)**2/(1+rate*radius**2))
    margin, square = sp.symbols('margin square', positive=True)
    zero((8*rate+4*rate**2*radius**2)*square+2*freq**2*(1-2*square)
         -freq**2*(1-square)/(1+rate*radius**2)
         -((8*rate-2*freq**2+4*rate**2*radius**2)*square+freq**2*(1-square))
         -freq**2*(1-square)*rate*radius**2/(1+rate*radius**2))
    zero(8*(freq**2/4+margin)-2*freq**2-8*margin)
    print('PASS quadratures, Laplacian, norm and barrier')


def einstein_maxwell(metric, potential, coords, point, label):
    indices = range(4)
    evaluate = lambda expr: expr.subs(point).applyfunc(sp.cancel)
    inverse = evaluate(metric).inv()
    deriv = [evaluate(metric.diff(coord)) for coord in coords]
    hess = [[evaluate(metric.diff(first, second)) for second in coords] for first in coords]
    inv_deriv = [-inverse*entry*inverse for entry in deriv]

    def gamma(upper, gradient):
        return [sp.Matrix(4, 4, lambda row, col: sum(
            upper[top, low]*(gradient[row][col, low]+gradient[col][row, low]
                             -gradient[low][row, col])/2 for low in indices)) for top in indices]

    christ = gamma(inverse, deriv)
    changes = [[left+right for left, right in zip(gamma(inv_deriv[axis], deriv),
                                                  gamma(inverse, hess[axis]))] for axis in indices]
    field = potential.jacobian(coords).T-potential.jacobian(coords)
    value = evaluate(field)
    raised = inverse*value*inverse
    invariant = sum(value.multiply_elementwise(raised))
    stress = 2*value*inverse*value.T-evaluate(metric)*invariant/2
    for row, col in product(indices, repeat=2):
        ricci = sum(changes[top][top][row, col]-changes[col][top][row, top]
                    +sum(christ[top][top, low]*christ[low][row, col]
                         -christ[top][col, low]*christ[low][row, top] for low in indices)
                    for top in indices)
        zero(ricci-stress[row, col])
    divergence = sp.zeros(1, 4)
    for axis in indices:
        change = (inv_deriv[axis]*value*inverse+inverse*value*inv_deriv[axis]
                  +inverse*evaluate(field.diff(coords[axis]))*inverse)
        divergence += change.row(axis)+(inverse*deriv[axis]).trace()*raised.row(axis)/2
    for component in divergence:
        zero(component)
    print('PASS exact Ricci and Maxwell:', label)


def examples():
    time, radius, polar, angle = sp.symbols('time radius polar angle', real=True)
    mass, spin, charge = 3, 1, 2
    sine_sq = 1-polar**2
    sigma = radius**2+spin**2*polar**2
    delta = radius**2-2*mass*radius+spin**2+charge**2
    principal = sp.Matrix([1, 0, 0, -spin*sine_sq])
    secondary = sp.Matrix([spin, 0, 0, -radius**2-spin**2])
    metric = ((-delta*principal*principal.T+sine_sq*secondary*secondary.T)/sigma
              +sp.diag(0, sigma/delta, sigma/sine_sq, 0))
    zero(metric.det()+sigma**2)
    einstein_maxwell(metric, -charge*radius*principal/sigma, (time, radius, polar, angle),
                     {radius: 8, polar: sp.Rational(2, 5)}, 'Kerr-Newman')
    axial = sp.Symbol('z', real=True)
    harmonic = sp.S.One
    stream = sp.S.Zero
    for center, weight in [(0, 2), (5, 3)]:
        distance = sp.sqrt(radius**2+(axial-center)**2)
        harmonic += weight/distance
        stream -= weight*(axial-center)/distance
        zero(harmonic.diff(radius, 2)+harmonic.diff(radius)/radius+harmonic.diff(axial, 2))
        zero(stream.diff(radius)+radius*harmonic.diff(axial))
        zero(stream.diff(axial)-radius*harmonic.diff(radius))
        metric = sp.diag(-harmonic**-2, harmonic**2, harmonic**2, radius**2*harmonic**2)
        einstein_maxwell(metric, sp.Matrix([1/harmonic, 0, 0, 0]), (time, radius, axial, angle),
                         {radius: 12, axial: 0}, 'extreme RN' if not center else 'two-centre MP')


def breton_manko():
    radius, axial = sp.symbols('rho z', real=True)
    mass, charge, gap = map(sp.Integer, (2, 1, 8))
    diff = mass**2-charge**2
    scale = mass*gap+2*mass**2-charge**2
    mu = (gap**2-4*diff)/scale**2
    half = sp.S.One
    spin = sp.sqrt((diff-half**2)/mu)/mass
    plus, minus, lower, upper = [sp.sqrt(radius**2+(axial+offset)**2)
                                  for offset in (5, 3, -3, -5)]
    beta = 2*diff+sp.I*mass*spin*mu*scale
    first = (diff*(4*half**2*(plus*minus+lower*upper)+gap**2*(plus*lower+minus*upper))
             +(half**2*(gap**2-4*diff)-mass**2*spin**2*gap**2*mu)*(plus*upper+minus*lower)
             -2*sp.I*spin*mass*gap*mu*half*scale*(plus*upper-minus*lower))
    second = 2*mass*gap*half*(gap*half*(plus+minus+lower+upper)-beta*(plus-minus-lower+upper))
    third = charge*second/mass
    magnitude = lambda expr: expr*sp.conjugate(expr)
    gamma_sq = ((magnitude(first)-magnitude(second)+magnitude(third))
                /(16*gap**4*half**4*plus*minus*lower*upper))
    force = diff/(gap**2-4*diff)
    zero(force-sp.Rational(3, 52))
    zero(gamma_sq.subs({radius: 0, axial: 0})-(1+4*force)**-2)
    zero(gamma_sq.subs({radius: 0, axial: 9})-1)
    if not (force > 0 and spin > 0):
        raise AssertionError('wrong branch')
    point = {radius: 4, axial: 0}
    jet = lambda expr: sp.cancel(sp.expand_complex(expr.subs(point)))
    ernst, electric = (first-second)/(first+second), third/(first+second)
    lapse = sp.re(jet(ernst))+magnitude(jet(electric))
    for field in (ernst, electric):
        lap = jet(field.diff(radius, 2)+field.diff(axial, 2)+field.diff(radius)/radius)
        coupling = sum((jet(ernst.diff(coord))+2*sp.conjugate(jet(electric))*jet(electric.diff(coord)))
                       *jet(field.diff(coord)) for coord in (radius, axial))
        zero(sp.cancel(lapse*lap-coupling))
    print('PASS Breton-Manko Ernst pair and axis force:', force)
    pair_tensor_check(radius, axial, point, ernst, electric, gamma_sq, jet)


def pair_tensor_check(radius, axial, point, ernst, electric, gamma_sq, evaluate):
    time, angle = sp.symbols('time angle', real=True)
    plane = (radius, axial)
    delta = sp.Matrix([coord-point[coord] for coord in plane])

    def polynomial(value, gradient, hessian):
        return value+gradient.dot(delta)+delta.dot(hessian*delta)/2

    def local(field):
        gradient = sp.Matrix([evaluate(field.diff(coord)) for coord in plane])
        hessian = sp.Matrix(2, 2, lambda row, col: evaluate(field.diff(plane[row], plane[col])))
        return polynomial(evaluate(field), gradient, hessian)

    def integrate(gradient):
        derivative = gradient.jacobian(plane).subs(point).applyfunc(sp.cancel)
        zero(derivative[0, 1]-derivative[1, 0])
        return polynomial(0, gradient.subs(point).applyfunc(sp.cancel), derivative)

    ernst, electric, conformal = map(local, (ernst, electric, gamma_sq))
    lapse = sp.re(ernst)+sp.re(electric)**2+sp.im(electric)**2
    star = sp.Matrix([[0, -1], [1, 0]])
    gradient = lambda field: sp.Matrix([field.diff(coord) for coord in plane])
    twist = gradient(sp.im(ernst))+2*(sp.re(electric)*gradient(sp.im(electric))
                                      -sp.im(electric)*gradient(sp.re(electric)))
    omega = integrate(radius/lapse**2*star*twist)
    azimuth = integrate(-omega*gradient(sp.re(electric))-radius/lapse*star*gradient(sp.im(electric)))
    clock = sp.Matrix([1, 0, 0, -omega])
    metric = -lapse*clock*clock.T+sp.diag(0, conformal, conformal, radius**2)/lapse
    einstein_maxwell(metric, sp.Matrix([sp.re(electric), 0, 0, azimuth]),
                     (time, radius, axial, angle), point, 'Breton-Manko')


def stress(seed, count):
    generator = random.Random(seed)
    for index in range(count):
        radius = 1e-10 if index == 0 else 10**generator.uniform(-10, -0.4)
        freq = generator.uniform(0.1, 4)
        rate = freq**2/4+10**generator.uniform(-5, 0)
        angle = generator.uniform(-math.pi/2, math.pi/2)
        cosine, sine = math.cos(angle), math.sin(angle)
        radial = 2*(1+rate*radius**2)*cosine**2/radius
        axial = -2*freq*cosine*sine
        correction = axial**2/(radius*(math.hypot(radial, axial)+radial))
        residual = ((8*rate+4*rate**2*radius**2)*cosine**2
                    +2*freq**2*(1-2*cosine**2)-correction)
        lower = (8*rate-2*freq**2+4*rate**2*radius**2)*cosine**2+freq**2*sine**2
        if not (lower > 0 and residual >= lower-1e-12):
            raise AssertionError(('barrier', index))
        scale = 10**generator.uniform(-80, -1)
        offset = generator.uniform(0.6, 1.8)
        distance = math.hypot(offset, radius)
        physical = scale*radius
        large = math.hypot(physical, scale*offset)+scale*offset
        for axis, argument in ((True, large), (False, physical**2/large)):
            height = math.log(argument)/2-math.log(physical)+math.log(scale)/2
            normalized = height+math.log(radius) if axis else height
            expected = (1 if axis else -1)*math.log(distance+offset)/2
            if abs(normalized-expected) > 2e-13:
                raise AssertionError(('pole', index, axis))
    print('PASS seeded barrier and pole caps:', count)
    return {'seed': seed, 'passed': count, 'minimum_scaled_radius': 1e-10}


if __name__ == '__main__':
    target()
    identities()
    examples()
    breton_manko()
    certificate = {'target': 'curvature, Hessian, coframe dilation and translated twist',
                   'weyl': 'quadratures, Laplacian, row norm, drift bound and barrier',
                   'exact_ricci_maxwell': ['Kerr-Newman', 'extreme RN', 'two-centre MP', 'Breton-Manko'],
                   'pair_ernst': 'pass', 'axis_force': '3/52', 'stress': stress(1677, 20000),
                   'status': 'pass'}
    output = Path(__file__).resolve().parent/'results'/'certificate.json'
    output.parent.mkdir(exist_ok=True)
    output.write_bytes((json.dumps(certificate, sort_keys=True, indent=2)+'\n').encode())
