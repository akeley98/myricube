#! /usr/bin/python3 -i
# Hacked-together Python client for myricube.

import sys
import os
import ctypes
from nbt import nbt
import anvil
import numpy as np
import pickle


file_dir = os.path.split(__file__)[0]
lib = ctypes.cdll.LoadLibrary(os.path.join(file_dir, "./libmyricube-cvoxel.so"))

if len(sys.argv) != 2: raise Exception("Need 1 cmd line arg: world filename")
world_filename = sys.argv[1]

code = lib.myricube_select_world(bytes(world_filename, "utf-8"))
if code != 0: raise Exception("myricube_select_world failed")
sys.stderr.write("Opened world '%s'\n" % world_filename)

"""Set the voxel at the (x,y,z) coordinate of the current world to the
given color (8-bit red, green, blue)"""
def set_rgb(x, y, z, r, g, b):
    lib.myricube_set(int(x), int(y), int(z), rgb(r, g, b))

"""Convert 8-bit RGB triple to 32-bit opaque voxel value (last argument to Set)"""
def rgb(r, g, b):
    return min(max(r, 0), 255) | min(max(g, 0), 255) << 8 | min(max(b, 0), 255) << 16 | (1 << 31)

"""Set the voxel at the (x,y,z) coordinate of the current world to the
given 32-bit voxel value. NOTE: 0 is an empty voxel."""
def Set(x, y, z, voxel32):
    lib.myricube_set(int(x), int(y), int(z), int(voxel32))

"""Get the 32-bit value of the voxel at the given coordinate of the
current world. NOTE: At the moment, the underlying C library may
create a new chunk group on disk, so this is not a truly read-only
operation."""
def get(x, y, z):
    return lib.myricube_get(int(x), int(y), int(z))

# Launch myricube to view the current world.
os.environ["myricube_app"] = "ViewWorld"
os.environ["myricube_world"] = world_filename
pid = os.fork()
if pid == 0:
    myricube_bin = os.path.join(file_dir, "./myricube-bin")
    os.execvp(myricube_bin, (myricube_bin,))

# Launch demo if myricube_py_demo environment variable is set to nonzero value.
do_demo = False
try:
    do_demo = int(os.environ["myricube_py_demo"])
except KeyError:
    pass




with open("texture_dict.pickle", 'rb') as handle:
    textures = pickle.load(handle)


def chunk_iter():
    for s in range(24):
        for y in range(16):
            for z in range(16):
                for x in range(16):
                    yield (x, 16*s + y, z)


def region_load(region,offset = (0,0)):
    offset_x,offset_z = offset
    for chunk_x in range(32):
        print(offset,f"{chunk_x}/32")
        for chunk_z in range(32):
            try:
                chunk = anvil.Chunk.from_region(region, chunk_x, chunk_z)
            except Exception as e:
                print(e)
            for block,cord in zip(chunk.stream_chunk(),chunk_iter()):
                b = block.id
                if b  != "air":
                    if b not in textures or textures[b] is None:
                        r,g,b = 100,100,100
                    else:
                        r,g,b = textures[b]
                    x = chunk_x*16 + cord [0] + offset_x*32*16
                    y = cord[1]
                    z = chunk_z*16 + cord[2] + offset_z*32*16
                    set_rgb(x,y-64,z,r,g,b)



region_folder = "/home/mantissa/minecraft_tomorrowland/saves/epic_mountain_lake_house/region/"
for i in range(0,8):
    for j in range(-4,4):
        try:
            region = anvil.Region.from_file(region_folder + f'/r.{i}.{j}.mca')
            region_load(region, offset = (i,j))
        except Exception as e:
            print(e)
