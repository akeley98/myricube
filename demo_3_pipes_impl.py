from random import randrange
from random import choice
from time import sleep

from iMyricube import *

radius = 133
ox = -radius - 1
oy = 256 + radius
oz = -radius - 1

up = 0
down = 1
left = 2
right = 3
forward = 4
back = 5

try:
    while 1:
        # Clear the world periodically.
        fill(ox-radius, oy-radius, oz-radius, ox+radius, oy+radius, oz+radius, 0)

        # One pipe per iteration
        for pipes in range(18):
            low = -radius // 2
            high = +radius // 2
            x = randrange(ox + low, ox + high)
            y = randrange(oy + low, oy + high)
            z = randrange(oz + low, oz + high)

            # Pick a color for this pipe.
            n = randrange(3)

            if n == 0:
                r = randrange(88, 255)
                g = randrange(88, 255)
                b = 88
            elif n == 1:
                r = randrange(88, 255)
                g = 88
                b = randrange(88, 255)
            else:
                r = 88
                g = randrange(88, 255)
                b = randrange(88, 255)

            direction = right
            pipe_in_bounds = True

            # One straight segment of the pipe per iteration.
            while pipe_in_bounds:
                choices = (
                    (left, right, forward, back),
                    (left, right, forward, back),
                    (up, down, forward, back),
                    (up, down, forward, back),
                    (up, down, left, right),
                    (up, down, left, right))[direction]

                direction = choice(choices)

                # Generate one straight segment of pipe in the chosen direction
                for iter in range(randrange(10, 20)):
                    # The money function
                    set_rgb(x, y, z, r, g, b)

                    if direction == up: y += 1
                    elif direction == down: y -= 1
                    elif direction == left: x -= 1
                    elif direction == right: x += 1
                    elif direction == forward: z += 1
                    else: z -= 1

                    pipe_in_bounds &= -radius <= x - ox <= radius
                    pipe_in_bounds &= -radius <= y - oy <= radius
                    pipe_in_bounds &= -radius <= z - oz <= radius
                    sleep(0.001)
                    if not pipe_in_bounds: break
except KeyboardInterrupt:
    fill(ox-radius, oy-radius, oz-radius, ox+radius, oy+radius, oz+radius, 0)
    raise
