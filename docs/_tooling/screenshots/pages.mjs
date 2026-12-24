// The documentation pages that show a capture, and the lines of them the tool
// writes.
//
// A page shows a picture in a `{figure}` block (PNG) or, on the home page, in
// an `<img>` (WebP). Two facts of either are the picture's, not the page's:
// how wide the file is, and what is visible in it (the scenario's
// `describes`). `--emit` writes both from the capture's record, so a
// recapture whose crop grew by a row, or whose control has a new name, leaves
// no page to edit by hand. The caption is the page's own and is never
// touched.
//
// A figure whose picture is still to be captured names a placeholder, an SVG
// of the picture's own name beside where the PNG will be: the docs build and
// the figure contract need a file. The first capture puts the PNG in its
// place and deletes the placeholder.

import { readdir, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';

/** Folders under `docs/` that hold no page. */
const NOT_PAGES = new Set(['_build', '_static', '_tooling', 'jupyter_execute', '.ipynb_checkpoints']);

const FIGURE = /^```\{figure\} (\S+)$/;
const IMAGE_TAG = /<img\b[^>]*>/g;

/** The picture a page's link names, as `<topic>/<name>`; null for any other file. */
function pictureOf(page, target, screenshots, extensions) {
  const file = path.resolve(path.dirname(page), target);
  const relative = path.relative(screenshots, file);
  const { dir, name, ext } = path.parse(relative);
  if (relative.startsWith('..') || dir === '' || !extensions.includes(ext)) return null;
  return `${dir}/${name}`;
}

/** Every Markdown page under `docs`. */
async function markdownPages(folder) {
  const pages = [];
  for (const entry of await readdir(folder, { withFileTypes: true })) {
    const full = path.join(folder, entry.name);
    if (entry.isDirectory()) {
      if (!NOT_PAGES.has(entry.name)) pages.push(...await markdownPages(full));
    } else if (entry.name.endsWith('.md')) {
      pages.push(full);
    }
  }
  return pages.sort();
}

/**
 * Which pages show which picture.
 *
 * @param {string} docsRoot
 * @returns {Promise<Map<string, string[]>>} the pages (absolute paths) of each
 *   picture, by `<topic>/<name>`; a placeholder counts as its picture
 */
export async function pagesByPicture(docsRoot) {
  const screenshots = path.join(docsRoot, '_static', 'screenshots');
  const shown = new Map();
  const note = (picture, page) => {
    if (picture === null) return;
    const pages = shown.get(picture) ?? [];
    if (!pages.includes(page)) pages.push(page);
    shown.set(picture, pages);
  };
  for (const page of await markdownPages(docsRoot)) {
    const text = await readFile(page, 'utf8');
    for (const line of text.split('\n')) {
      const figure = FIGURE.exec(line);
      if (figure !== null) note(pictureOf(page, figure[1], screenshots, ['.png', '.svg']), page);
    }
    for (const [tag] of text.matchAll(IMAGE_TAG)) {
      const sources = [/\bsrc="([^"]+)"/.exec(tag)?.[1], ...(/\bsrcset="([^"]+)"/.exec(tag)?.[1] ?? '').split(',')];
      for (const source of sources) {
        const target = source?.trim().split(/\s+/)[0];
        if (target) note(pictureOf(page, target, screenshots, ['.webp']), page);
      }
    }
  }
  return shown;
}

/** A figure block's option line set to `value`, in place or as the block's first line. */
function setOption(options, name, value) {
  const line = `:${name}: ${value}`;
  const at = options.findIndex(option => option.startsWith(`:${name}:`));
  if (at === -1) options.unshift(line);
  else options[at] = line;
}

function placedFigures(text, page, picture, record, screenshots) {
  const lines = text.split('\n');
  for (let index = 0; index < lines.length; index += 1) {
    const figure = FIGURE.exec(lines[index]);
    if (figure === null || pictureOf(page, figure[1], screenshots, ['.png', '.svg']) !== picture) continue;
    lines[index] = lines[index].replace(/\.svg$/, '.png');
    let end = index + 1;
    while (lines[end]?.startsWith(':')) end += 1;
    const options = lines.slice(index + 1, end);
    // Inserted ones go to the front, so the last set is the first line.
    setOption(options, 'width', `${record.emitted_px.split('x')[0]}px`);
    setOption(options, 'alt', record.describes);
    lines.splice(index + 1, end - index - 1, ...options);
    index += options.length;
  }
  return lines.join('\n');
}

function placedImages(text, page, picture, record, screenshots) {
  const [width, height] = record.emitted_px.split('x');
  return text.replace(IMAGE_TAG, tag => {
    const source = /\bsrc="([^"]+)"/.exec(tag)?.[1];
    if (source === undefined || pictureOf(page, source, screenshots, ['.webp']) !== picture) return tag;
    return [['width', width], ['height', height], ['alt', record.describes.replaceAll('&', '&amp;').replaceAll('"', '&quot;')]]
      .reduce((written, [name, value]) => written.replace(new RegExp(`\\b${name}="[^"]*"`), () => `${name}="${value}"`), tag);
  });
}

/**
 * Write a published picture's width and description into every page that
 * shows it, and put it in place of its placeholder.
 *
 * Each page is read right before it is written, so a run of an hour does not
 * put back what somebody edited meanwhile.
 *
 * @param {string} docsRoot
 * @param {string[]} pages - the pages that show it (`pagesByPicture`)
 * @param {{topic: string, name: string, describes: string, emitted_px: string, format: string}} record
 * @returns {Promise<string[]>} the pages whose text changed
 */
export async function placePicture(docsRoot, pages, record) {
  const screenshots = path.join(docsRoot, '_static', 'screenshots');
  const picture = `${record.topic}/${record.name}`;
  const place = record.format === 'webp' ? placedImages : placedFigures;
  const changed = [];
  for (const page of pages) {
    const before = await readFile(page, 'utf8');
    const after = place(before, page, picture, record, screenshots);
    if (after === before) continue;
    await writeFile(page, after, 'utf8');
    changed.push(page);
  }
  await rm(path.join(screenshots, `${picture}.svg`), { force: true });
  return changed;
}
