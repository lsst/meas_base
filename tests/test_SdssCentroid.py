# This file is part of meas_base.
#
# Developed for the LSST Data Management System.
# This product includes software developed by the LSST Project
# (https://www.lsst.org).
# See the COPYRIGHT file at the top-level directory of this distribution
# for details of code ownership.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import unittest

import numpy as np

import lsst.geom
from lsst.meas.base.tests import (AlgorithmTestCase, CentroidTransformTestCase,
                                  SingleFramePluginTransformSetupHelper)
import lsst.afw.detection
import lsst.afw.geom
import lsst.afw.image
import lsst.afw.table
import lsst.utils.tests

# N.B. Some tests here depend on the noise realization in the test data
# or from the numpy random number generator.
# For the current test data and seed value, they pass, but they may not
# if the test data is regenerated or the seed value changes.  I've marked
# these with an "rng dependent" comment.  In most cases, they test that
# the measured instFlux lies within 2 sigma of the correct value, which we
# should expect to fail sometimes.


class AsymmetricPsf(lsst.afw.detection.Psf):
    """A PSF made of two round Gaussians that have different centers.

    Parameters
    ----------
    size : `int`, optional
        Number of rows and columns of the kernel image.
    """

    components = ((0.75, 0.0, 0.0, 2.0), (0.25, 1.0, -0.7, 3.0))
    """Flux, x and y of the center, and sigma of each Gaussian (`tuple`)."""

    def __init__(self, size=35):
        lsst.afw.detection.Psf.__init__(self, isFixed=True)
        self.size = size

    @classmethod
    def evaluate(cls, x, y, sigma=0.0):
        """Return the PSF convolved with a round Gaussian.

        Parameters
        ----------
        x, y : `numpy.ndarray`
            Position relative to that of the source.
        sigma : `float`, optional
            Size of the Gaussian.

        Returns
        -------
        values : `numpy.ndarray`
            Surface brightness for a flux of 1.
        """
        result = 0.0
        for flux, x0, y0, s in cls.components:
            variance = s**2 + sigma**2
            result = result + flux*np.exp(-0.5*((x - x0)**2 + (y - y0)**2)/variance)/(2*np.pi*variance)
        return result

    def _doComputeKernelImage(self, position=None, color=None):
        image = lsst.afw.image.ImageD(self.computeBBox(self.getAveragePosition()))
        y, x = np.mgrid[image.getY0():image.getY0() + self.size, image.getX0():image.getX0() + self.size]
        image.array[:, :] = self.evaluate(x, y)
        image.array[:, :] /= image.array.sum()
        return image

    def _doComputeBBox(self, position=None, color=None):
        return lsst.geom.Box2I(lsst.geom.Point2I(-(self.size//2), -(self.size//2)),
                               lsst.geom.Extent2I(self.size, self.size))

    def _doComputeShape(self, position=None, color=None):
        return lsst.afw.geom.Quadrupole(5.0, 5.0, 0.0)


class WingedPsf(AsymmetricPsf):
    """A round PSF with wings, made of two concentric Gaussians.
    """

    components = ((0.7, 0.0, 0.0, 2.0), (0.3, 0.0, 0.0, 5.0))

    def getAveragePosition(self):
        return lsst.geom.Point2D(0.0, 0.0)


class SdssCentroidTestCase(AlgorithmTestCase, lsst.utils.tests.TestCase):

    def setUp(self):
        self.center = lsst.geom.Point2D(50.1, 49.8)
        self.bbox = lsst.geom.Box2I(lsst.geom.Point2I(-20, -30),
                                    lsst.geom.Extent2I(140, 160))
        self.dataset = lsst.meas.base.tests.TestDataset(self.bbox)
        self.dataset.addSource(100000.0, self.center)

    def makeAlgorithm(self, ctrl=None):
        """Construct an algorithm and return both it and its schema.
        """
        if ctrl is None:
            ctrl = lsst.meas.base.SdssCentroidControl()
        schema = lsst.meas.base.tests.TestDataset.makeMinimalSchema()
        algorithm = lsst.meas.base.SdssCentroidAlgorithm(ctrl, "base_SdssCentroid", schema)
        return algorithm, schema

    def testSingleFramePlugin(self):
        """Test calling the algorithm through the plugin interface.
        """
        task = self.makeSingleFrameMeasurementTask("base_SdssCentroid")
        exposure, catalog = self.dataset.realize(10.0, task.schema, randomSeed=0)
        task.run(catalog, exposure)
        record = catalog[0]
        self.assertFalse(record.get("base_SdssCentroid_flag"))
        self.assertFalse(record.get("base_SdssCentroid_flag_edge"))
        self.assertFalse(record.get("base_SdssCentroid_flag_notAtMaximum"))
        self.assertFalse(record.get("base_SdssCentroid_flag_near_edge"))
        self.assertFalse(record.get("base_SdssCentroid_flag_resetToPeak"))
        self.assertFalse(record.get("base_SdssCentroid_flag_badError"))
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_x"), record.get("truth_x"), rtol=0.005)
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_y"), record.get("truth_y"), rtol=0.005)

    def testMonteCarlo(self):
        """Test an ideal simulation, with no noise.

        Demonstrate that:

        - We get exactly the right answer, and
        - The reported uncertainty agrees with a Monte Carlo test of the noise.
        """
        algorithm, schema = self.makeAlgorithm()
        exposure, catalog = self.dataset.realize(0.0, schema, randomSeed=1)
        record = catalog[0]
        x = record.get("truth_x")
        y = record.get("truth_y")
        instFlux = record.get("truth_instFlux")
        algorithm.measure(record, exposure)
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_x"), x, rtol=1E-4)
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_y"), y, rtol=1E-4)
        for noise in (0.001, 0.01):
            xList = []
            yList = []
            xErrList = []
            yErrList = []
            nSamples = 1000
            for repeat in range(nSamples):
                # By using ``repeat`` to seed the RNG, we get results which
                # fall within the tolerances defined below. If we allow this
                # test to be truly random, passing becomes RNG-dependent.
                exposure, catalog = self.dataset.realize(noise*instFlux, schema, randomSeed=repeat)
                record = catalog[0]
                algorithm.measure(record, exposure)
                xList.append(record.get("base_SdssCentroid_x"))
                yList.append(record.get("base_SdssCentroid_y"))
                xErrList.append(record.get("base_SdssCentroid_xErr"))
                yErrList.append(record.get("base_SdssCentroid_yErr"))
            xMean = np.mean(xList)
            yMean = np.mean(yList)
            xErrMean = np.mean(xErrList)
            yErrMean = np.mean(yErrList)
            xStandardDeviation = np.std(xList)
            yStandardDeviation = np.std(yList)
            self.assertFloatsAlmostEqual(xErrMean, xStandardDeviation, rtol=0.2)   # rng dependent
            self.assertFloatsAlmostEqual(yErrMean, yStandardDeviation, rtol=0.2)   # rng dependent
            self.assertLess(abs(xMean - x), 3.0*xErrMean / nSamples**0.5)   # rng dependent
            self.assertLess(abs(yMean - y), 3.0*yErrMean / nSamples**0.5)   # rng dependent

    def testBinnedUncertainty(self):
        """Test that the reported uncertainty of an extended source, for which
        the image is binned, agrees with a Monte Carlo test.
        """
        shape = lsst.afw.geom.Quadrupole(12.0, 12.0, 0.0)
        dataset = lsst.meas.base.tests.TestDataset(self.bbox)
        dataset.addSource(100000.0, self.center, shape)
        for binmax in (1, 16):
            with self.subTest(binmax=binmax):
                ctrl = lsst.meas.base.SdssCentroidControl()
                ctrl.binmax = binmax
                algorithm, schema = self.makeAlgorithm(ctrl)
                xList = []
                xErrList = []
                for repeat in range(300):
                    exposure, catalog = dataset.realize(100.0, schema, randomSeed=repeat)
                    record = catalog[0]
                    algorithm.measure(record, exposure)
                    xList.append(record.get("base_SdssCentroid_x"))
                    xErrList.append(record.get("base_SdssCentroid_xErr"))
                self.assertFloatsAlmostEqual(np.mean(xErrList), np.std(xList), rtol=0.3)  # rng dependent

    def testAsymmetricPsf(self):
        """Test that the position does not depend on the size of the source if
        the PSF is asymmetric.
        """
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(-60, -70), lsst.geom.Extent2I(221, 241))
        dataset = lsst.meas.base.tests.TestDataset(bbox)
        dataset.addSource(100000.0, self.center)
        algorithm, schema = self.makeAlgorithm()
        exposure, catalog = dataset.realize(1.0, schema, randomSeed=0)
        exposure.setPsf(AsymmetricPsf())
        y, x = np.mgrid[bbox.beginY:bbox.endY, bbox.beginX:bbox.endX]
        record = catalog[0]
        # With the last three sizes the image is binned by 2, 2 and 4. The
        # correction for the asymmetry is exact only for a PSF with the profile
        # of a Gaussian, so a small part of the shift is left with binning.
        for sigma in (0.0, 1.0, 3.0, 4.0, 7.0):
            with self.subTest(sigma=sigma):
                image = AsymmetricPsf.evaluate(x - self.center.x, y - self.center.y, sigma)
                exposure.image.array[:, :] = 1.0E5*image
                algorithm.measure(record, exposure)
                self.assertFalse(record.get("base_SdssCentroid_flag"))
                self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_x"), self.center.x,
                                             atol=0.02, rtol=None)
                self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_y"), self.center.y,
                                             atol=0.02, rtol=None)

    def testRoundPsf(self):
        """Test that binning a round PSF does not change the position, also if
        the peak is far from the center, as it can be in a saturated star.
        """
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(601, 601))
        center = lsst.geom.Point2D(300.3, 299.6)
        y, x = np.mgrid[bbox.beginY:bbox.endY, bbox.beginX:bbox.endX]
        image = np.exp(-0.5*((x - center.x)**2 + (y - center.y)**2)/6.0**2)
        exposure = lsst.afw.image.ExposureF(bbox)
        exposure.image.array[:, :] = 1.0E5*np.minimum(image, 0.1)
        exposure.variance.array[:, :] = 100.0
        exposure.setPsf(lsst.afw.detection.GaussianPsf(11, 11, 1.5))
        for offset in (-12, -8, 8, 12):
            positions = []
            for binKernel in (True, False):
                control = lsst.meas.base.SdssCentroidControl()
                control.binKernel = binKernel
                control.doFootprintCheck = False
                control.maxDistToPeak = -1.0
                schema = lsst.afw.table.SourceTable.makeMinimalSchema()
                schema.getAliasMap().set("slot_Centroid", "centroid")
                algorithm = lsst.meas.base.SdssCentroidAlgorithm(control, "centroid", schema)
                record = lsst.afw.table.SourceCatalog(schema).addNew()
                peak = lsst.geom.Point2I(300 + offset, 300)
                footprint = lsst.afw.detection.Footprint(lsst.afw.geom.SpanSet.fromShape(5, offset=peak))
                footprint.addPeak(peak.x, peak.y, 1.0)
                record.setFootprint(footprint)
                algorithm.measure(record, exposure)
                positions.append(record.getCentroid())
            with self.subTest(offset=offset):
                self.assertPairsAlmostEqual(positions[0], positions[1], maxDiff=0.05)

    def testRoundPsfWithWings(self):
        """Test that the kernel for a binned image has the profile of the PSF.

        The amount of binning depends on the width of the smoothed source, so
        a kernel with another profile changes the scatter of the positions.
        """
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(0, 0), lsst.geom.Extent2I(401, 401))
        center = lsst.geom.Point2D(200.3, 199.6)
        y, x = np.mgrid[bbox.beginY:bbox.endY, bbox.beginX:bbox.endX]
        source = 100.0*np.exp(-0.5*((x - center.x)**2 + (y - center.y)**2)/4.0**2)
        exposure = lsst.afw.image.ExposureF(bbox)
        exposure.variance.array[:, :] = 100.0
        exposure.setPsf(WingedPsf())
        rng = np.random.RandomState(5)
        peak = lsst.geom.Point2I(200, 200)
        footprint = lsst.afw.detection.Footprint(lsst.afw.geom.SpanSet.fromShape(15, offset=peak))
        footprint.addPeak(peak.x, peak.y, 1.0)
        for i in range(20):
            exposure.image.array[:, :] = source + rng.normal(scale=10.0, size=source.shape)
            positions = []
            for binKernel in (True, False):
                control = lsst.meas.base.SdssCentroidControl()
                control.binKernel = binKernel
                control.maxDistToPeak = -1.0
                algorithm, schema = self.makeAlgorithm(control)
                record = lsst.afw.table.SourceCatalog(schema).addNew()
                record.setFootprint(footprint)
                algorithm.measure(record, exposure)
                positions.append(lsst.geom.Point2D(record.get("base_SdssCentroid_x"),
                                                   record.get("base_SdssCentroid_y")))
            with self.subTest(i=i):
                self.assertPairsAlmostEqual(positions[0], positions[1], maxDiff=1E-4)

    def testUncertaintyUnits(self):
        """Test that the uncertainty does not depend on the units of the image.
        """
        algorithm, schema = self.makeAlgorithm()
        exposure, catalog = self.dataset.realize(10.0, schema, randomSeed=0)
        record = catalog[0]
        errors = []
        for scale in (1.0, 1E-4):
            scaled = exposure.clone()
            scaled.image.array[:, :] *= scale
            scaled.variance.array[:, :] *= scale**2
            algorithm.measure(record, scaled)
            errors.append((record.get("base_SdssCentroid_xErr"), record.get("base_SdssCentroid_yErr")))
        self.assertFloatsAlmostEqual(np.array(errors[1]), np.array(errors[0]), rtol=1E-4)

    def testEdge(self):
        task = self.makeSingleFrameMeasurementTask("base_SdssCentroid")
        exposure, catalog = self.dataset.realize(10.0, task.schema, randomSeed=2)
        psfImage = exposure.getPsf().computeImage(self.center)
        # construct a box that won't fit the full PSF model
        bbox = psfImage.getBBox()
        bbox.grow(-5)
        subImage = lsst.afw.image.ExposureF(exposure, bbox)
        # we also need to install a smaller footprint, or NoiseReplacer
        # complains before we even get to measuring the centroid
        record = catalog[0]
        spanSet = lsst.afw.geom.SpanSet(bbox)
        newFootprint = lsst.afw.detection.Footprint(spanSet)
        peak = record.getFootprint().getPeaks()[0]
        newFootprint.addPeak(peak.getFx(), peak.getFy(), peak.getPeakValue())
        record.setFootprint(newFootprint)
        # just measure the one object we've prepared for
        task.measure(catalog, subImage)
        self.assertTrue(record.get("base_SdssCentroid_flag"))
        self.assertTrue(record.get("base_SdssCentroid_flag_edge"))

    def testNearEdge(self):
        task = self.makeSingleFrameMeasurementTask("base_SdssCentroid")
        exposure, catalog = self.dataset.realize(10.0, task.schema, randomSeed=2)
        psfImage = exposure.getPsf().computeImage(self.center)
        # construct a box that won't fit the full PSF model
        bbox = psfImage.getBBox()
        bbox.grow(-3)
        subImage = lsst.afw.image.ExposureF(exposure, bbox)
        # we also need to install a smaller footprint, or NoiseReplacer
        # complains before we even get to measuring the centroid
        record = catalog[0]
        spanSet = lsst.afw.geom.SpanSet(bbox)
        newFootprint = lsst.afw.detection.Footprint(spanSet)
        peak = record.getFootprint().getPeaks()[0]
        newFootprint.addPeak(peak.getFx(), peak.getFy(), peak.getPeakValue())
        record.setFootprint(newFootprint)
        # just measure the one object we've prepared for
        task.measure(catalog, subImage)
        self.assertTrue(record.get("base_SdssCentroid_flag_near_edge"))
        self.assertTrue(record.get("base_SdssCentroid_flag"))

    def testNo2ndDerivative(self):
        task = self.makeSingleFrameMeasurementTask("base_SdssCentroid")
        exposure, catalog = self.dataset.realize(10.0, task.schema, randomSeed=3)
        # cutout a subimage around object in the test image
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(self.center), lsst.geom.Extent2I(1, 1))
        bbox.grow(20)
        subImage = lsst.afw.image.ExposureF(exposure, bbox)
        # A completely flat image will trigger the no 2nd derivative error
        subImage.image.array[:] = 0
        task.measure(catalog, subImage)
        self.assertTrue(catalog[0].get("base_SdssCentroid_flag"))
        self.assertTrue(catalog[0].get("base_SdssCentroid_flag_noSecondDerivative"))

    def testNotAtMaximum(self):
        task = self.makeSingleFrameMeasurementTask("base_SdssCentroid")
        exposure, catalog = self.dataset.realize(10.0, task.schema, randomSeed=4)
        # cutout a subimage around the object in the test image
        bbox = lsst.geom.Box2I(lsst.geom.Point2I(self.center), lsst.geom.Extent2I(1, 1))
        bbox.grow(20)
        subImage = lsst.afw.image.ExposureF(exposure, bbox)
        # zero out the central region, which will destroy the maximum
        subImage.image.array[18:22, 18:22] = 0
        task.measure(catalog, subImage)
        self.assertTrue(catalog[0].get("base_SdssCentroid_flag"))
        self.assertTrue(catalog[0].get("base_SdssCentroid_flag_notAtMaximum"))

    def testNegative(self):
        """Test that negative sources are well measured, without error flags.
        """
        dataset = lsst.meas.base.tests.TestDataset(self.bbox)
        dataset.addSource(-10000.0, self.center, negative=True)
        task = self.makeSingleFrameMeasurementTask("base_SdssCentroid")
        exposure, catalog = dataset.realize(10.0, task.schema, randomSeed=4)

        task.run(catalog, exposure)
        record = catalog[0]
        self.assertFalse(record.get("base_SdssCentroid_flag"))
        self.assertFalse(record.get("base_SdssCentroid_flag_edge"))
        self.assertFalse(record.get("base_SdssCentroid_flag_notAtMaximum"))
        self.assertFalse(record.get("base_SdssCentroid_flag_near_edge"))
        self.assertFalse(record.get("base_SdssCentroid_flag_resetToPeak"))
        self.assertFalse(record.get("base_SdssCentroid_flag_badError"))
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_x"), record.get("truth_x"), rtol=0.005)
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_y"), record.get("truth_y"), rtol=0.005)
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_xErr"), 0.024, rtol=0.02)
        self.assertFloatsAlmostEqual(record.get("base_SdssCentroid_yErr"), 0.024, rtol=0.02)


class SdssCentroidTransformTestCase(CentroidTransformTestCase,
                                    SingleFramePluginTransformSetupHelper,
                                    lsst.utils.tests.TestCase):
    controlClass = lsst.meas.base.SdssCentroidControl
    algorithmClass = lsst.meas.base.SdssCentroidAlgorithm
    transformClass = lsst.meas.base.SdssCentroidTransform
    flagNames = ('flag', 'flag_edge', 'flag_badData')
    singleFramePlugins = ('base_SdssCentroid',)
    forcedPlugins = ('base_SdssCentroid',)


class TestMemory(lsst.utils.tests.MemoryTestCase):
    pass


def setup_module(module):
    lsst.utils.tests.init()


if __name__ == "__main__":
    lsst.utils.tests.init()
    unittest.main()
