import bpy
from math import pi
import math

def cylinder_between(p1, p2, r):
  x1, y1, z1 = p1
  x2, y2, z2 = p2
  dx = x2 - x1
  dy = y2 - y1
  dz = z2 - z1    
  dist = math.sqrt(dx**2 + dy**2 + dz**2)

  bpy.ops.mesh.primitive_cylinder_add(
      radius = r, 
      depth = dist,
      location = (dx/2 + x1, dy/2 + y1, dz/2 + z1)   
  ) 

  phi = math.atan2(dy, dx) 
  theta = math.acos(dz/dist) 

  bpy.context.object.rotation_euler[1] = theta 
  bpy.context.object.rotation_euler[2] = phi 
  


#file_name = 'data/lognormal/lognormal_N1k_L1_mean_02_std_015_buffered.txt'
#file_name = 'data/lognormal/lognormal_N3k_L1_mean_04_std_0025_1.txt'
file_name = 'data/lognormal_N5k_L1_mean_035_std_01_1_test.txt'
#file_name = 'data/mono_dispersed/mono_dispersed_particles.txt'

foo = open(file_name, 'r')
data = []
for line in foo:
    line = line.strip()
    if not line.startswith("#"):
        line = line.split()
        data.append(line)
foo.close()

zoom = 300
data = [ [float(c)*zoom for c in r] for r in data]

#v = sum([4/3*pi*(r[3]/zoom)**3 for r in data])
#print('Total volume:', v)

print('spheres:',len(data))

r = data[0][3]
pos = (data[0][0], data[0][1], data[0][2])
bpy.ops.object.select_all(action='DESELECT')
bpy.ops.mesh.primitive_uv_sphere_add(radius=r, location=pos)
sphere = bpy.context.object

for i in range(1, len(data)): #len(data)
    #if data[i][2] > 1: continue
    #if data[i][0] > 5: continue
    #if data[i][1] > 5: continue
    ob = sphere.copy()
    ob.location = (data[i][0], data[i][1], data[i][2])
    radius = data[i][3]/r
    ob.scale = (radius, radius, radius)
    #ob.data = sphere.data.copy() # uncomment this, if you want full copies and no linked duplicates
    bpy.context.collection.objects.link(ob)
#bpy.context.scene.update()
#'''
file_name = 'data/lognormal/bonded_between.txt'
#file_name = 'data/mono_dispersed/mono_Y72e8_T72e6_v0_t100_tr10_fractured.txt'
foo = open(file_name, 'r')
bonds = []
for line in foo:
    line = line.strip()
    if not line.startswith("#"):
        line = line.split()
        bonds.append(line)
foo.close()
bonds = [[int(c) for c in r] for r in bonds]

print('bondes:',len(bonds))


i = bonds[0][0] - 1
j = bonds[0][1] - 1
    
r = min(data[i][3], data[j][3])
    
x1, y1, z1 = data[i][:3]
x2, y2, z2 = data[j][:3]
dx = x2 - x1
dy = y2 - y1
dz = z2 - z1    
dist = math.sqrt(dx**2 + dy**2 + dz**2)

bpy.ops.mesh.primitive_cylinder_add(
      radius = r, 
      depth = dist,
      location = (dx/2 + x1, dy/2 + y1, dz/2 + z1)   
  ) 
cylinder = bpy.context.object
phi = math.atan2(dy, dx) 
theta = math.acos(dz/dist) 
cylinder.rotation_euler[1] = theta 
cylinder.rotation_euler[2] = phi

for ib in range(1, len(bonds)):
    i = bonds[ib][0] - 1
    j = bonds[ib][1] - 1
    
    r = min(data[i][3], data[j][3])*1.5
    
    x1, y1, z1 = data[i][:3]
    x2, y2, z2 = data[j][:3]
    dx = x2 - x1
    dy = y2 - y1
    dz = z2 - z1    
    dist = math.sqrt(dx**2 + dy**2 + dz**2)
    
    ob = cylinder.copy() 
    #change radius, orientation and height
    #print(ob.dimensions)
    #ob.dimensions[0] = r
    #ob.dimensions[1] = r
    ob.dimensions = [r,r, dist]
    ob.location = (dx/2 + x1, dy/2 + y1, dz/2 + z1)
    phi = math.atan2(dy, dx) 
    theta = math.acos(dz/dist) 
    ob.rotation_euler[1] = theta 
    ob.rotation_euler[2] = phi
    
    bpy.context.collection.objects.link(ob)
    
bpy.ops.object.select_all(action='DESELECT')
#'''