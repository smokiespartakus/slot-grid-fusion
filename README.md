# Slot Grid for Fusion

**DISCLAIMER: Pure AI Slop!**

A Fusion add-in that cuts a row of vertical rounded slots through the walls you select. Every edge of a face keeps a solid margin, and each slot is as tall as that margin allows.

## Installation

1. In Fusion, open **Utilities → Add-Ins** (or press **Shift+S**).
2. Click **+** and choose **Script or add-in from device**.
3. Select the `SlotGrid` folder, the one that contains `SlotGrid.py`.
4. Select **SlotGrid** in the list and click **Run**.

The command appears under **Solid → Modify → Slot Grid**.

## Settings

| Setting | Default | Description |
|---|---|---|
| Walls | | Flat or cylindrical faces to cut. Select one side of each wall only. |
| Set number of slots | On | Choose how many slots each face gets. Their width is worked out so that the row fills the wall exactly, with the rib width and horizontal margin you set. The result line shows it. Turn it off to set the slot width yourself. |
| Number of slots | 3 | Shown when the option above is on. Tangent faces that are joined count as one. Faces with a gap between them, such as panels between dividers, each get this many. |
| Slot width | 10 mm | Shown when you don't set the number of slots. Width of each slot. The height follows from the wall and the vertical margin. |
| Rib width | 5 mm | Material left between neighbouring slots. |
| Horizontal margin | 5 mm | Material left beside the slots, up to the edges of the face and any existing holes. |
| Vertical margin | 5 mm | Material left above and below the slots, up to the edges of the face and any existing holes. |
| Fully rounded ends | On | Turn it off to set a corner radius. |
| Corner radius | 2 mm | Shown when the ends are not fully rounded. At most half the slot width is used. |
| Turn 90° | Off | Slots on flat faces follow the Z axis. Turn this on if they come out sideways, for instance in a design where Y is up. |
| Join tangent faces | On | Selected faces that run smoothly into each other get one continuous row. Turn it off to give each its own row, with a margin between them. |
| Preview | On | Turn it off if many slots make the dialog slow. |

## Good to know

- Make both margins larger than the wall thickness, or slots run into the neighbouring wall.
- With **Turn 90°** on, the margins turn with the slots: horizontal is still beside them.
- Near sloped and curved edges, the smaller margin is kept in every direction and the larger one is also kept in its own direction.
- Slots are never cut off at an angle. Under a sloped or stepped edge each slot gets its own height, and a slot that meets an existing hole is split in two. Slots that would be shorter than they are wide are left out.
- The row is centred on the wall. Space left over goes to the two ends. To get exactly the horizontal margin there, turn on **Set number of slots**. If the sides of a face are not straight, that margin is measured where the outer slots come closest to them.
- Each slot goes through one wall. The thickness is measured behind the face, so the far side of a box is not touched.
- Selected faces on the same plane or cylinder that share an edge get one continuous row. Faces that don't touch, such as panels between dividers, each get their own.
- With **Join tangent faces** on, so do selected faces that are tangent to each other, such as a flat wall that runs into a rounded end. There is no margin along the line where they meet, and the slots run along the axis of the curve, also with **Turn 90°** on. Select every face you want in the row; tangent neighbours are not added for you. If a curve is too tight for the slot width, the faces get separate rows and a message says so.
- On cylinders the slots run along the axis and are cut straight. Ribs are narrowest on the inside, and that is where the rib width is kept. Around a full cylinder or another closed wall they may be slightly wider, so that the row meets up.
- One run can cut at most 1000 slots.
- In a parametric design the result is a timeline group with a base feature (the cutters) and a Combine cut. It doesn't follow later changes to the wall. To change it, delete the group and run the command again.

## Tests

`python tests/test_slotcore.py` checks the geometry without Fusion.
