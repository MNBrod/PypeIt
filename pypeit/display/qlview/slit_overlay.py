"""
Class that stores the logic needed to draw clickable slits on top of a raw image
"""

from __future__ import annotations

from typing import Dict, Optional

import numpy as np
from ginga.canvas.types.basic import Polygon, Text

from pypeit.slittrace import SlitTraceSet

from . import display_geometry


class SlitOverlay:
    def __init__(self, dc) -> None:
        """
        Parameters
        ----------
        dc : ginga draw-class namespace
            The Ginga drawing-class namespace used to instantiate canvas
            objects such as ``Polygon`` and ``Text``.
        """
        self.dc = dc
        self.slit_polys: Dict[str, Polygon] = {}
        self.slit_labels: Dict[str, Text] = {}
        self._labels_visible: bool = False

    def build(
        self,
        slittraceset_dict: Dict[str, SlitTraceSet],
        transforms: Dict[str, np.ndarray],
        canvas,
        slit_names: Optional[Dict[str, str]] = None,
        show_labels: bool = False,
    ) -> Dict[str, Polygon]:
        """Add slit polygons (and optionally labels) to *canvas*.

        Much of this logic is taken from show spec2D but adapted to use Polygons
        instead of lines for slit edges (so we can register callbacks)

        Parameters
        ----------
        slittraceset_dict : dict
            Mapping of detector or mosaic name (e.g. ``"DET01"``, ``"MSC02"``)
            → SlitTraceSet.
        transforms : dict
            Transforms from the spectrograph's ``qlview_display_transforms``
            method, which place each detector or mosaic in the display image.
            Slit traces without a transform are not drawn.
        canvas : DrawingCanvas
            Canvas already attached to the viewer. Caller must clear it first.
        slit_names : dict, optional
            Mapping of slit key → OBJNAME from mask design.
        show_labels : bool
            Whether labels are visible immediately after build.

        Returns
        -------
        dict
            Mapping of slit key → Polygon.  Slit keys include the detector or
            mosaic name (e.g. ``"MSC03:S406"``; see
            :func:`~pypeit.display.qlview.display_geometry.slit_key`), because
            SPAT_IDs repeat across detectors.
        """
        self.slit_polys.clear()
        self.slit_labels.clear()
        self._labels_visible = show_labels

        for detname, slittrace in display_geometry.display_slits(
            slittraceset_dict, transforms
        ).items():
            tform = transforms[detname]
            sampling = max(1, slittrace.nspec // 20)

            # Label position: left edge of slit, 85% down (near bottom)
            label_row = int(0.85 * slittrace.nspec)

            for idx, spat_id in enumerate(slittrace.spat_id):
                slit_key = display_geometry.slit_key(detname, spat_id)
                x_vals, y_vals = display_geometry.slit_outline(
                    slittrace, tform, idx, sampling=sampling
                )
                poly = Polygon(
                    list(zip(x_vals.tolist(), y_vals.tolist())),
                    color="green",
                    linewidth=2,
                    fill=True,
                    fillcolor="green",
                    fillalpha=0.05,
                )
                canvas.add(poly, redraw=False)
                self.slit_polys[slit_key] = poly

                label_text = slit_key
                if slit_names and slit_key in slit_names:
                    label_text = f"{slit_key} ({slit_names[slit_key]})"
                label_x, label_y = display_geometry.to_display(
                    tform, label_row, slittrace.left_init[label_row,idx]
                )
                label = Text(
                    float(label_x), float(label_y), label_text,
                    color="yellow",
                    fontsize=10,
                    rot_deg=90,
                )
                self.slit_labels[slit_key] = label
                if show_labels:
                    canvas.add(label, redraw=False)

        canvas.update_canvas(whence=3)
        return dict(self.slit_polys)

    def set_labels_visible(self, visible: bool, canvas) -> None:
        """Toggle the visibility of all slit label ``Text`` objects on the canvas.

        This method is a no-op when *visible* already matches the current
        ``_labels_visible`` state.

        Parameters
        ----------
        visible : bool
            ``True`` to add all slit labels to *canvas*; ``False`` to remove
            them.
        canvas : DrawingCanvas
            The Ginga canvas that holds the slit overlay objects.

        Returns
        -------
        None
        """
        if visible == self._labels_visible:
            return
        self._labels_visible = visible
        for label in self.slit_labels.values():
            if visible:
                if not canvas.has_object(label):
                    canvas.add(label, redraw=False)
            else:
                if canvas.has_object(label):
                    canvas.delete_object(label, redraw=False)
        canvas.update_canvas(whence=3)

    def activate(self, slit_key: str, canvas) -> None:
        """Highlight the polygon for *slit_key* by setting its color to blue.

        Parameters
        ----------
        slit_key : str
            The slit identifier (e.g. ``"MSC03:S1234"``) whose polygon
            should be highlighted.
        canvas : DrawingCanvas
            The Ginga canvas that holds the slit overlay objects.

        Returns
        -------
        None
        """
        poly = self.slit_polys.get(slit_key)
        if poly is None:
            return
        poly.color = "blue"
        canvas.update_canvas(whence=3)

    def deactivate(self, slit_key: str, canvas) -> None:
        """Restore the polygon for *slit_key* to its default green color.

        Parameters
        ----------
        slit_key : str
            The slit identifier (e.g. ``"MSC03:S1234"``) whose polygon
            should be deactivated.
        canvas : DrawingCanvas
            The Ginga canvas that holds the slit overlay objects.

        Returns
        -------
        None
        """
        poly = self.slit_polys.get(slit_key)
        if poly is None:
            return
        poly.color = "green"
        canvas.update_canvas(whence=3)
