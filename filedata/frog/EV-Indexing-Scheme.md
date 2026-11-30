This file describes the common indexing scheme for Bezier patches of equal degree around an extraordinary vertex to be used in the symmetric quadratic gluing project.

## Control Point Indexing
The scheme uses 5 indices.
The first index describes the sector.
Sectors are counted counter-clockwise around the EV.
Here is an example for valence 6:
```
   /--+--\    
  +       +   
 / \  1  / \  
+   \   /   + 
| 2  \ /  0 | 
+-----E-----+
| 3  / \  5 | 
+   /   \   + 
 \ /  4  \ /  
  +       +   
   \__+__/    
```

The second and third level indicate the position of the patch in the sector.
The patch $(0,0)$ will always be directly at the EV, and the $(0, x)$ side of each patch should touch the $(x,0)$ side of the next patch.
As an example, here is the patch $0$ from above with 3 rings of patches:
```
      +---+---+---+
     /0,2/1,2/2,2/
    +---+---+---+
   /0,1/1,1/2,1/
  +---+---+---+
 /0,0/1,0/2,0/
E---+---+---+
```
Within each patch, the next two indices indicate the position of the control points in the same way.
The point $(0,0)$ should be in the direction of the EV, and the $(0,x)$ side of patches at the border should touch the $(x,0)$ side of patches in the next sector.
As an example, here is the patch $(0,1)$ with degree $3$ from above:
```
   0,3---1,3---2,3---3,3
   /     /     /     /
  0,2---1,2---2,2---3,2
  /     /     /     /
 0,1---1,1---2,1---3,1
 /     /     /     /
0,0---1,0---2,0---3,0
```
The full index of each control point would therefore be:
```
   1,0,1,0,3---1,0,1,1,3---1,0,1,2,3---1,0,1,3,3
      /           /           /           /
  1,0,1,0,2---1,0,1,1,2---1,0,1,2,2---1,0,1,3,2
     /           /           /           /
 1,0,1,0,1---1,0,1,1,1---1,0,1,2,1---1,0,1,3,1
    /           /           /           /
1,0,1,0,0---1,0,1,1,0---1,0,1,2,0---1,0,1,3,0
```
After these indices, of course each control point might carry data that is itself multi-dimensional and thus have additional indices.
For example, each reference configuration should have a total size of $v \times R \ times R \times (p+1) \times (p+1) \times 2$.
Furthermore, in situations where only the first ring of patches is used, the second and third index might be omitted.

## Symmetries
When listing functions that are generated from a single seed function using a representation of the dihedral group, the operations should be applied in order
```
  {1, s, r, rs, r^2, r^2 s, ...}
```
where $s$ is the reflection and $r$ is the rotation.
For the cyclic group we use the (obvious) order
```
  {1, r, r^2, ...}
```
## Function Order
When listing functions for a generating system, prefer to put higher symmetric functions first.
In particular, the functions for Philipp's generating systems will have the 1 fully symmetric functions before following up with the $2v$ others.
