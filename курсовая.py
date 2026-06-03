#!/usr/bin/env python
# coding: utf-8

# In[5]:


import matplotlib.pyplot as plt
import numpy as np 

sequence = "GGAAAGGGGGGGGGUUUGGAAAAGGGUUUUGGGGG"
structure = "..(((.........)))..((((...))))....."

stack_1 = []
loop = []
free = []

for i, symbol in enumerate(structure):
    if symbol == '(':
        stack_1.append(i)
    elif symbol == ')':
        stack_1.pop()
    elif symbol == '.':
        if stack_1:
            loop.append(i)
        else:
            free.append(i)

pairs = {}
stack = []

for i, symbol in enumerate(structure):
    if symbol == '(':
        stack.append(i)
    elif symbol == ')':
        if stack:
            open_pos = stack.pop()
            pairs[open_pos] = i 
            pairs[i] = open_pos

y = []
level = 1
level_2 = 1

for i, symbol in enumerate(structure):
    if symbol == '(':
        level += 1
        y.append(level)
        level_2 += 1
    elif symbol == ')':
        y.append(level)
        level -= 1
        level_2 -= 1
    elif i in loop:
        y.append(None)
    else:
        y.append(level_2)

x = [] 
level_x = 0

for i, symbol in enumerate(structure):
    if symbol == '(':
        x.append(level_x)
    elif symbol == ')':
        x.append(level_x + 1)
    elif symbol == '.' and i in loop:
        x.append(None)
    else:
        level_x += 1
        x.append(level_x)

for i in range(len(structure)):
    if i in pairs and i < pairs[i]:
        j = pairs[i]
        plt.plot([x[i], x[j]], [y[i], y[j]], 'c--')
        plt.grid()

saved_loop_coords = {} 
all_loops_groups = []

if loop:
    current_group = [loop[0]]
    for k in range(1, len(loop)):
        if loop[k] == loop[k-1] + 1:
            current_group.append(loop[k])
        else:
            all_loops_groups.append(current_group)
            current_group = [loop[k]]
    all_loops_groups.append(current_group)

max_y_global = 0

for group_indices in all_loops_groups:
    start_idx = group_indices[0] - 1
    end_idx = group_indices[-1] + 1

    x_start_val = x[start_idx]
    y_start_val = y[start_idx]
    x_end_val = x[end_idx]
    y_end_val = y[end_idx]

    num_nucleotides = len(group_indices)
    base_width = abs(x_end_val - x_start_val)
    
    arc_height = max(0.8, min(1.5, num_nucleotides * 0.25))  
    
    x_center = (x_start_val + x_end_val) / 2
    y_base = y_start_val
    
    w = base_width
    h = arc_height
    
    if h > 0:
        R = (w**2 + 4*h**2) / (8*h)
    else:
        R = w/2
        
    y_circle_center = y_base - (R - h)
    
    angle_start_geom = np.arctan2(y_start_val - y_circle_center, x_start_val - x_center)
    angle_end_geom = np.arctan2(y_end_val - y_circle_center, x_end_val - x_center)
    
    angle_plot_start = angle_end_geom
    angle_plot_end = angle_start_geom + 2 * np.pi
    
    angles_arc = np.linspace(angle_plot_start, angle_plot_end, 100)
    arc_x_line = x_center + R * np.cos(angles_arc)
    arc_y_line = y_circle_center + R * np.sin(angles_arc)
    
    plt.plot(arc_x_line, arc_y_line, 'b-', linewidth=1.5)

    loop_angles = np.linspace(angle_plot_start, angle_plot_end, num_nucleotides + 2)[1:-1]
    
    max_y_local = 0
    loop_x_coords = []
    loop_y_coords = []
    
    for idx, angle in zip(group_indices, loop_angles):
        new_x = x_center + R * np.cos(angle)
        new_y = y_circle_center + R * np.sin(angle)
        
        saved_loop_coords[idx] = (new_x, new_y)
        loop_x_coords.append(new_x)
        loop_y_coords.append(new_y)
        
        if new_y > max_y_local:
            max_y_local = new_y
            
    plt.scatter(loop_x_coords, loop_y_coords, color='blue', s=50, zorder=5)
    if max_y_local > max_y_global:
        max_y_global = max_y_local

    for i in group_indices:
        x[i] = np.nan
        y[i] = np.nan

plt.ylim(0, max(y_base, max_y_global) + 0.5)
plt.xlim(0, max([val for val in x if not np.isnan(val)]) + 1)
plt.plot(x, y, "b-", marker="o")
plt.grid(True)
plt.axis('equal')

for i in range(len(sequence)):
    if i in saved_loop_coords:
        lx, ly = saved_loop_coords[i]
        plt.text(lx, ly + 0.15, sequence[i], 
                 ha='center', va='bottom', 
                 fontsize=9, fontweight='bold', color='darkred')
    elif x[i] is not None and not np.isnan(x[i]):
        plt.text(x[i], y[i] + 0.15, sequence[i], 
                 ha='center', va='bottom', 
                 fontsize=9, fontweight='bold', color='darkred')

plt.show()


# In[ ]:




