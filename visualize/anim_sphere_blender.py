import bpy
from math import pi
import math
import numpy as np
#import matplotlib

#cmap = matplotlib.cm.get_cmap('Spectral')


file_name = '../../mono_dispersed_particles.txt'

data = np.loadtxt(file_name)

zoom = 500
data = data*zoom

#v = sum([4/3*pi*(r[3]/zoom)**3 for r in data])
#print('Total volume:', v)

print('spheres:',len(data))

r = data[0,3]
pos = data[0,:3]

bpy.ops.object.select_all(action='DESELECT')
bpy.data.objects['Cube'].select_set(True) # Blender 2.8x  
bpy.ops.object.delete()
bpy.ops.mesh.primitive_uv_sphere_add(radius=r, location=pos)
sphere = bpy.context.object
sphere.name = 'Sphere-0'
#mat = bpy.data.materials.new(name='color')
#sphere.active_material = mat
#mat.diffuse_color = (1,0,0,1)
N = len(data)
for i in range(1, N):
    ob = sphere.copy()
    ob.name = 'Sphere-{}'.format(i)
    ob.location = data[i,:3]
    radius = data[i,3]/r
    ob.scale = (radius, radius, radius)
    #c1, c2, c3 = np.random.uniform(0,1,3)
    #mat = bpy.data.materials.new(name='color')
    #ob.active_material = mat
    #mat.diffuse_color = (c1,c2,c3,1)
    bpy.context.collection.objects.link(ob)

bpy.ops.object.select_all(action='DESELECT')



folder = 'hex_Y72e6_T72e5_v1_t10000_tr1/'
tmax = 10000
interv = 5
key = 0
for k in range(4000,tmax+1,20):
    file = folder + 't_' + str(k).rjust(7,'0') + '.txt'
    data = np.loadtxt(file)*zoom
    key = key + 1
    print('frame:', key)
    bpy.context.scene.frame_set(key)
    for i in range(N):
        objname = 'Sphere-{}'.format(i)
        sp = bpy.data.objects[objname]
        sp.location = data[i,:3]
        sp.keyframe_insert(data_path='location', index=-1)
    
#'''