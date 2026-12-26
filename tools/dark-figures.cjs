// Optional palette renderer for the book's scientific plots. Requires pngjs 7.
// Each pair specifies a light ink and its dark-mode counterpart. Work in the
// original plot's sRGB coordinates to retain the coverage of antialiased edges.
const { PNG } = require('pngjs')
const { readFileSync, readdirSync, mkdirSync, writeFileSync } = require('node:fs')
const { join } = require('node:path')
const figures = join(__dirname, '..', 'figures')
const output = join(figures, 'dark')

const paper = [0xffffff, 0x102731]
const ink = [0x162e49, 0xf0f6fa]
const axes = [0x506480, 0xb8cedf]
const plots = [
  paper, ink, axes, [0xe4ecf0, 0x29434f],
  [0x0a7d7a, 0x5aded1], [0xcc5624, 0xff9966]
]
const tree = [
  paper, [0x163949, 0xedf6fb], [0x536a76, 0xb8cedf],
  [0xdfe8ea, 0x2c4752], [0xb4c7cd, 0x52707b]
]
const palettes = {
  'ancestral-uncertainty': [
    ...tree, [0x00695f, 0x5aded1], [0xac491f, 0xff9966], [0x633f8c, 0xd3afff]
  ],
  'root-location': [
    ...tree, [0x00776c, 0x5aded1], [0xb24b22, 0xff9966], [0x61438a, 0xd3afff]
  ],
  contrasts: [
    paper, [0x153d51, 0xedf6fb], [0x00726b, 0x5aded1], [0xb24820, 0xff9966]
  ],
  outliers: [
    ...plots, [0x5faaa8, 0x64c9c0], [0xebf4f4, 0x183f46],
    [0xfbf1ed, 0x483735], [0xe8e7e3, 0x39454c]
  ],
  // The two highest rates have white numerals. They become dark numerals
  // on bright cells. The other cells retain pale lettering on a dark field.
  rates: [
    paper, ink, axes, [0xf1f6f9, 0x183540], [0xb7d7d9, 0x205058],
    [0x88bfbf, 0x276460], [0x7db9b9, 0x286c68],
    [0x439a99, 0x5cbead], [0x0a7d7a, 0x9af4dc]
  ],
  sharing: [paper, ink, axes]
}

const rgb = n => [n >> 16, (n >> 8) & 255, n & 255]
const mix = (a, b, t) => a.map((v, i) => v + t * (b[i] - v))
const dot = (a, b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2]

// A pixel on an edge is a mixture of two inks. Find the closest line
// segment in the source palette and use the same fraction in the new one.
function colourScale(palette) {
  const colours = palette.map(pair => pair.map(rgb))
  const segments = []
  for (const [a, darkA] of colours) {
    for (const [b, darkB] of colours) {
      if (a === b) break
      const delta = b.map((v, i) => v - a[i])
      segments.push({ a, darkA, darkB, delta, length2: dot(delta, delta) })
    }
  }
  const cache = new Map(palette.map(([a, b]) => [a, rgb(b)]))
  return value => {
    if (cache.has(value)) return cache.get(value)
    const point = rgb(value)
    let min = Infinity, colour
    for (const { a, darkA, darkB, delta, length2 } of segments) {
      const diff = point.map((v, i) => v - a[i])
      const t = Math.min(1, Math.max(0, dot(diff, delta) / length2))
      const error = diff.map((v, i) => v - t * delta[i])
      const distance = dot(error, error)
      if (distance < min) {
        min = distance
        colour = mix(darkA, darkB, t).map(Math.round)
      }
    }
    cache.set(value, colour)
    return colour
  }
}

mkdirSync(output, { recursive: true })
for (const name of readdirSync(figures).filter(name => name.endsWith('.png'))) {
  const plot = PNG.sync.read(readFileSync(join(figures, name)))
  const colour = colourScale(palettes[name.slice(0, -4)] || plots)
  const pixels = plot.data
  // These four unlabelled matrices use a continuous blue-to-yellow scale.
  // Lift its shadow end uniformly, without remapping low values to labels.
  const matrices = name === 'sharing.png'
  if (matrices && (plot.width !== 1783 || plot.height !== 509)) {
    throw Error('Check the sharing matrix boundaries after resizing')
  }
  for (let i = 0; i < pixels.length; i += 4) {
    const value = pixels.readUInt32BE(i) >>> 8
    const x = (i / 4) % plot.width, y = Math.floor(i / 4 / plot.width)
    const cell = matrices && y >= 77 && y <= 407 &&
      [96, 539, 983, 1426].some(left => x >= left && x < left + 332)
    const result = cell ? mix(rgb(value), [240, 250, 255], 0.14).map(Math.round) : colour(value)
    pixels.set(result, i)
  }
  writeFileSync(join(output, name), PNG.sync.write(plot))
}
