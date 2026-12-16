from setuptools import setup


def readme():
    with open('README.md') as fh:
        return fh.read()


setup(
    name = 'GridTools',
    version = '1.3',
    description = 'GRID-seq Analysis Toolkit',
    long_description = readme(),
    long_description_content_type = 'text/markdown',
    classifiers=[
        'Development Status :: 4 - Beta',
        'License :: OSI Approved :: MIT License',
        'Programming Language :: Python :: 3',
        'Topic :: Scientific/Engineering :: Bio-Informatics'
      ],
      keywords='GRID-seq, RNA–chromatin, RNA-DNA, interactome',
      url='https://github.com/biz007/gridtools',
      author='Bing Zhou',
      author_email='bzhou.sd@gmail.com',
      license='MIT',
      python_requires='>=3.10',
      install_requires=[
          'numpy>=1.23', 'pandas>=1.5', 'pysam>=0.21', 'h5py>=3.7'
      ],
      packages=[],
      scripts=['gridtools/GridTools.py'],
      zip_safe=False
)
