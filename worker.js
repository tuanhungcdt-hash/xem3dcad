importScripts('https://cdn.jsdelivr.net/npm/occt-import-js@0.0.23/dist/occt-import-js.js');
let occtP = null;
onmessage = async (e) => {
  const d = e.data;
  if (d.type === 'init') {
    try {
      occtP = occtimportjs({ wasmBinary: d.wasm });
      await occtP;
      postMessage({ type: 'ready' });
    } catch (err) { postMessage({ type: 'error', msg: String(err && err.message || err) }); }
    return;
  }
  if (d.type === 'read') {
    try {
      const occt = await occtP;
      postMessage({ type: 'stage', msg: 'tess' });
      const p = { linearUnit: 'millimeter', linearDeflectionType: 'bounding_box_ratio', linearDeflection: 0.001, angularDeflection: 0.5 };
      const buf = new Uint8Array(d.buffer);
      const r = d.format === 'iges' ? occt.ReadIgesFile(buf, p) : d.format === 'brep' ? occt.ReadBrepFile(buf, p) : occt.ReadStepFile(buf, p);
      if (!r || !r.success) { postMessage({ type: 'error', msg: 'parse' }); return; }
      const transfer = [];
      const meshes = r.meshes.map((m) => {
        const pos = new Float32Array(m.attributes.position.array);
        const nor = m.attributes.normal ? new Float32Array(m.attributes.normal.array) : null;
        const idx = new Uint32Array(m.index.array);
        transfer.push(pos.buffer, idx.buffer); if (nor) transfer.push(nor.buffer);
        return { name: m.name, color: m.color || null, pos, nor, idx, faces: m.brep_faces || [] };
      });
      postMessage({ type: 'result', meshes }, transfer);
    } catch (err) { postMessage({ type: 'error', msg: String(err && err.message || err) }); }
  }
};
