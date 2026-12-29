//! Drawing of raw float tiles with wgpu.

use crate::image::Limits;
use bytemuck::{Pod, Zeroable};
use eframe::egui::{PaintCallbackInfo, Rect};
use eframe::egui_wgpu::{CallbackResources, CallbackTrait, RenderState};
use eframe::wgpu::{self, util::DeviceExt};

#[derive(Clone, Copy, PartialEq, Eq)]
pub struct Style {
    pub color: ColorMap,
    pub asinh: bool,
}

#[derive(Clone, Copy, PartialEq, Eq)]
#[repr(u32)]
pub enum ColorMap {
    Gray = 0,
    GrayInverted = 1,
    /// Gray with the stretch centred on zero.
    CentredGray = 2,
    CentredGrayInverted = 3,
    BlueRed = 4,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Instance {
    rect: [f32; 4],
    size: [f32; 2],
    limits: [f32; 2],
    mode: [u32; 4],
}

#[derive(Clone)]
pub struct Texture {
    group: wgpu::BindGroup,
    pub width: usize,
    pub height: usize,
}

pub struct Gpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::RenderPipeline,
    layout: wgpu::BindGroupLayout,
}

impl Gpu {
    pub fn new(state: &RenderState) -> Self {
        let device = state.device.clone();
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("tile"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::FRAGMENT,
                ty: wgpu::BindingType::Texture {
                    sample_type: wgpu::TextureSampleType::Float { filterable: false },
                    view_dimension: wgpu::TextureViewDimension::D2,
                    multisampled: false,
                },
                count: None,
            }],
        });
        let shader = device.create_shader_module(wgpu::include_wgsl!("shader.wgsl"));
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("tile"),
            bind_group_layouts: &[Some(&layout)],
            ..Default::default()
        });
        let srgb = [("SRGB_TARGET", if state.target_format.is_srgb() { 1.0 } else { 0.0 })];
        let options = wgpu::PipelineCompilationOptions { constants: &srgb, ..Default::default() };
        let pipeline = device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
            label: Some("tile"),
            layout: Some(&pipeline_layout),
            vertex: wgpu::VertexState {
                module: &shader,
                entry_point: Some("vertex"),
                compilation_options: Default::default(),
                buffers: &[Some(wgpu::VertexBufferLayout {
                    array_stride: size_of::<Instance>() as u64,
                    step_mode: wgpu::VertexStepMode::Instance,
                    attributes: &wgpu::vertex_attr_array![0 => Float32x4, 1 => Float32x2, 2 => Float32x2, 3 => Uint32x4],
                })],
            },
            fragment: Some(wgpu::FragmentState {
                module: &shader,
                entry_point: Some("fragment"),
                compilation_options: options,
                targets: &[Some(state.target_format.into())],
            }),
            primitive: wgpu::PrimitiveState { topology: wgpu::PrimitiveTopology::TriangleStrip, ..Default::default() },
            depth_stencil: None,
            multisample: Default::default(),
            multiview_mask: None,
            cache: None,
        });
        Self { device, queue: state.queue.clone(), pipeline, layout }
    }

    pub fn upload(&self, width: usize, height: usize, pixels: &[f32]) -> Texture {
        let texture = self.device.create_texture_with_data(
            &self.queue,
            &wgpu::TextureDescriptor {
                label: Some("tile"),
                size: wgpu::Extent3d { width: width as u32, height: height as u32, depth_or_array_layers: 1 },
                mip_level_count: 1,
                sample_count: 1,
                dimension: wgpu::TextureDimension::D2,
                format: wgpu::TextureFormat::R32Float,
                usage: wgpu::TextureUsages::TEXTURE_BINDING,
                view_formats: &[],
            },
            wgpu::util::TextureDataOrder::LayerMajor,
            bytemuck::cast_slice(pixels),
        );
        let group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("tile"),
            layout: &self.layout,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: wgpu::BindingResource::TextureView(&texture.create_view(&Default::default())),
            }],
        });
        Texture { group, width, height }
    }

    /// Prepares tiles, each with its place on screen, for drawing inside `panel`.
    pub fn draw(&self, panel: Rect, tiles: Vec<(Texture, Rect)>, limits: Limits, style: Style) -> Draw {
        let x = |v: f32| (v - panel.left()) / panel.width() * 2.0 - 1.0;
        let y = |v: f32| 1.0 - (v - panel.top()) / panel.height() * 2.0;
        let instances: Vec<Instance> = tiles
            .iter()
            .map(|(t, r)| Instance {
                rect: [x(r.left()), y(r.bottom()), x(r.right()), y(r.top())],
                size: [t.width as f32, t.height as f32],
                limits: [limits.lo, limits.hi],
                mode: [style.color as u32, style.asinh as u32, 0, 0],
            })
            .collect();
        let buffer = self.device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("tiles"),
            contents: bytemuck::cast_slice(&instances),
            usage: wgpu::BufferUsages::VERTEX,
        });
        let groups = tiles.into_iter().map(|(t, _)| t.group).collect();
        Draw { pipeline: self.pipeline.clone(), buffer, groups }
    }
}

pub struct Draw {
    pipeline: wgpu::RenderPipeline,
    buffer: wgpu::Buffer,
    groups: Vec<wgpu::BindGroup>,
}

impl CallbackTrait for Draw {
    fn paint(&self, _: PaintCallbackInfo, pass: &mut wgpu::RenderPass<'static>, _: &CallbackResources) {
        if self.groups.is_empty() {
            return;
        }
        pass.set_pipeline(&self.pipeline);
        pass.set_vertex_buffer(0, self.buffer.slice(..));
        for (i, group) in (0u32..).zip(&self.groups) {
            pass.set_bind_group(0, group, &[]);
            pass.draw(0..4, i..i + 1);
        }
    }
}
