import bpy
import math
import numpy as np

file = 'data/mono_dispersed/rect_Y72e6_T72e6_v0_t100_tr10_micro_cracks.txt'
data = np.loadtxt(file)
zoom = 1000
data = data*zoom

print('number of micro cracks:', len(data))

c = data[0,:3]
w = data[0,3:6]
r = data[0,6]
h = data[0,7]
cl_id = data[0,8]

bpy.ops.mesh.primitive_cylinder_add(
      radius = r, 
      depth = h,
      location = c   
  ) 
cylinder = bpy.context.object
phi = math.atan2(w[1], w[0]) 
theta = math.acos(w[2]/zoom) 
cylinder.rotation_euler[1] = theta 
cylinder.rotation_euler[2] = phi

for ib in range(1, len(data)):
    c = data[ib,:3]
    w = data[ib,3:6]
    r = data[ib,6]
    h = data[ib,7]
    cl_id = data[ib,8]
    
    ob = cylinder.copy() 
    #change radius and height
    #->
    ob.location = c
    phi = math.atan2(w[1], w[0]) 
    theta = math.acos(w[2]/zoom) 
    ob.rotation_euler[1] = theta 
    ob.rotation_euler[2] = phi
    
    bpy.context.collection.objects.link(ob)

# spheres
data = np.loadtxt('data/mono_dispersed/rect_Y72e6_T72e6_v0_t100_tr10_fractured.txt')
data = data*zoom
print('spheres:',len(data))

r = data[0,3]
pos = data[0,:3]
bpy.ops.object.select_all(action='DESELECT')
bpy.ops.mesh.primitive_uv_sphere_add(radius=r, location=pos)
sphere = bpy.context.object

for i in range(1, len(data)): #len(data)
    #if data[i][2] > 1: continue
    #if data[i][0] > 5: continue
    #if data[i][1] > 5: continue
    ob = sphere.copy()
    ob.location = data[i,:3]
    radius = data[i,3]/r
    ob.scale = (radius, radius, radius)
    bpy.context.collection.objects.link(ob)
