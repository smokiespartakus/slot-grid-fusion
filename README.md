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
| Slot width | 10 mm | Width of each slot. The height follows from the wall and the vertical margin. |
| Rib width | 5 mm | Material left between neighbouring slots. |
| Horizontal margin | 5 mm | Material left beside the slots, up to the edges of the face and any existing holes. |
| Vertical margin | 5 mm | Material left above and below the slots, up to the edges of the face and any existing holes. |
| Fully rounded ends | On | Turn it off to set a corner radius. |
| Corner radius | 2 mm | Shown when the ends are not fully rounded. At most half the slot width is used. |
| Turn 90° | Off | Slots on flat faces follow the Z axis. Turn this on if they come out sideways, for instance in a design where Y is up. |
| Preview | On | Turn it off if many slots make the dialog slow. |

## Good to know

- Make both margins larger than the wall thickness, or slots run into the neighbouring wall.
- With **Turn 90°** on, the margins turn with the slots: horizontal is still beside them.
- Near sloped and curved edges, the smaller margin is kept in every direction and the larger one is also kept in its own direction.
- Slots are never cut off at an angle. Under a sloped or stepped edge each slot gets its own height, and a slot that meets an existing hole is split in two. Slots that would be shorter than they are wide are left out.
- The row is centred on the wall. Space left over goes to the two ends.
- Each slot goes through one wall. The thickness is measured behind the face, so the far side of a box is not touched.
- Selected faces that lie on the same plane or cylinder get one continuous row.
- On cylinders the slots run along the axis and are cut straight. Ribs are narrowest on the inside, and that is where the rib width is kept. Around a full cylinder they may be slightly wider, so that the row meets up.
- One run can cut at most 1000 slots.
- In a parametric design the result is a timeline group with a base feature (the cutters) and a Combine cut. It doesn't follow later changes to the wall. To change it, delete the group and run the command again.

## Tests

`python tests/test_slotcore.py` checks the geometry without Fusion.
